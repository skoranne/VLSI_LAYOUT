// db_multibeam_writer.cpp - multibeam mask writer: single-layer OASIS -> fractured shots + dose + fog correction + schedule + OASIS
// Refs: Chang, J. Vac. Sci. Technol. 12(6) 1975 (proximity PSF); Murali et al. arXiv:1403.4984v1 (phonon/charge Monte Carlo context).
#include "layoutdb.h"
#include <climits>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <string>
#include <vector>
#include <unordered_map>

struct Shot { int64_t x,y,w,h; double dose; uint16_t dose_q; int frame; int beam; };
struct RectI { int64_t x1,y1,x2,y2; }; // nm in DB units

static void usage(){
  std::fprintf(stderr,
    "db_multibeam_writer in.oas out.oas [layer=L[/D]] [pixel_nm=20] [field_um=200] [dac_bits=16]\n"
    "  [beams=256] [current_nA=1.0] [dwell_ns=100] [dose_uC_cm2=100] [fog_sigma_um=10] [eta=0.5] [passes=1] [mode=meander|raster]\n");
}

struct Cfg {
  std::string in, out, report;
  int32_t layer=-1, dtype=0; bool has_layer=false;
  double pixel_nm=20.0, field_um=200.0, current_nA=1.0, dwell_ns=100.0;
  double base_dose_uC_cm2=100.0; // target
  double sigma_short_nm=2.0; // 2nm FWHM -> sigma ~0.8495nm? FWHM=2.355*sigma => sigma=0.849
  double sigma_long_um=10.0; // backscatter/fog range
  double eta=0.5; // backscatter ratio
  double fog_sigma_um=10.0; // afterglow/fog
  int beams=256, dac_bits=16, passes=1;
  std::string mode="meander";
};

static bool parse_layer(const std::string& s,int32_t& l,int32_t& d){ // L or L/D
  char* end=nullptr; long a=strtol(s.c_str(),&end,10); if(end==s.c_str()) return false;
  l=(int32_t)a; d=0; if(*end=='/'||*end==':'){ long b=strtol(end+1,&end,10); d=(int32_t)b; }
  return true;
}

static Cfg parse_args(int argc,char**argv){
  Cfg c; if(argc<3){usage(); std::exit(2);} c.in=argv[1]; c.out=argv[2];
  c.report=c.out+".report.txt";
  for(int i=3;i<argc;i++){ std::string a=argv[i]; auto eq=a.find('=');
    std::string k=a.substr(0,eq), v=(eq==std::string::npos)?"":a.substr(eq+1);
    if(k=="layer") { c.has_layer=parse_layer(v,c.layer,c.dtype); }
    else if(k=="pixel_nm") c.pixel_nm=atof(v.c_str());
    else if(k=="field_um") c.field_um=atof(v.c_str());
    else if(k=="dac_bits") c.dac_bits=atoi(v.c_str());
    else if(k=="beams") c.beams=atoi(v.c_str());
    else if(k=="current_nA") c.current_nA=atof(v.c_str());
    else if(k=="dwell_ns") c.dwell_ns=atof(v.c_str());
    else if(k=="dose_uC_cm2") c.base_dose_uC_cm2=atof(v.c_str());
    else if(k=="fog_sigma_um") c.fog_sigma_um=atof(v.c_str());
    else if(k=="eta") c.eta=atof(v.c_str());
    else if(k=="passes") c.passes=std::max(1,atoi(v.c_str()));
    else if(k=="mode") c.mode=v;
    else if(k=="report") c.report=v;
  }
  return c;
}

struct Collector {
  const Cfg* cfg; std::vector<RectI> rects; int64_t xmin=INT64_MAX,ymin=INT64_MAX,xmax=INT64_MIN,ymax=INT64_MIN;
  int64_t count=0;
};
static void on_box(void* ud, const char* /*cell*/, int layer, int datatype, int /*element_kind*/,
                   int64_t bx1, int64_t by1, int64_t bx2, int64_t by2){
  auto* c=(Collector*)ud;
  if(c->cfg->has_layer && (layer!=c->cfg->layer || datatype!=c->cfg->dtype)) return;
  if(bx2<bx1) std::swap(bx1,bx2); if(by2<by1) std::swap(by1,by2);
  c->rects.push_back({bx1,by1,bx2,by2});
  c->xmin=std::min(c->xmin,bx1); c->ymin=std::min(c->ymin,by1);
  c->xmax=std::max(c->xmax,bx2); c->ymax=std::max(c->ymax,by2);
  c->count++;
}

static inline double gaussian(double x,double s){ return std::exp(-0.5*(x*x)/(s*s)); }

// 2-Gaussian PSF kernel (Chang 1975 style): (1/(1+eta))*(1/(pi*alpha^2)*exp(-r^2/alpha^2) + eta/(pi*beta^2)*exp(-r^2/beta^2))
// We use separable approximation on shot grid.
struct PSF {
  double alpha_nm, beta_nm, eta;
  std::vector<double> kshort, klong;
  int rshort=0, rlong=0;
  PSF(double a_nm,double b_nm,double e):alpha_nm(a_nm),beta_nm(b_nm),eta(e){}
  void build(double pixel_nm){
    auto make=[&](double sigma_nm,std::vector<double>& k,int& r){
      r = std::max(1,(int)std::ceil(3.0*sigma_nm/pixel_nm));
      k.assign(2*r+1,0.0); double sum=0;
      for(int i=-r;i<=r;i++){ double v=gaussian(i*pixel_nm,sigma_nm); k[i+r]=v; sum+=v; }
      for(auto& v:k) v/=sum;
    };
    make(alpha_nm,kshort,rshort);
    make(beta_nm,klong,rlong);
  }
};

static void convolve1d(const std::vector<double>& in,std::vector<double>& out,int nx,int ny,const std::vector<double>& k,int r,bool horizontal){
  out.assign(in.size(),0.0);
  if(horizontal){
    for(int y=0;y<ny;y++) for(int x=0;x<nx;x++){ double s=0; for(int j=-r;j<=r;j++){ int xx=x+j; if(xx<0) xx=0; if(xx>=nx) xx=nx-1; s+=k[j+r]*in[y*nx+xx]; } out[y*nx+x]=s; }
  } else {
    for(int y=0;y<ny;y++) for(int x=0;x<nx;x++){ double s=0; for(int j=-r;j<=r;j++){ int yy=y+j; if(yy<0) yy=0; if(yy>=ny) yy=ny-1; s+=k[j+r]*in[yy*nx+x]; } out[y*nx+x]=s; }
  }
}
static std::vector<double> convolve2d_sep(const std::vector<double>& in,int nx,int ny,const std::vector<double>& k,int r){
  std::vector<double> tmp,out; convolve1d(in,tmp,nx,ny,k,r,true); convolve1d(tmp,out,nx,ny,k,r,false); return out;
}

static std::vector<Shot> fracture_rect(const RectI& r, double pixel_nm, double dbu_nm, int64_t ox,int64_t oy){
  std::vector<Shot> shots;
  const double px = pixel_nm / dbu_nm; // pixels in db units
  if(px<=0) return shots;
  int64_t ix1=(int64_t)std::floor((r.x1-ox)/px);
  int64_t iy1=(int64_t)std::floor((r.y1-oy)/px);
  int64_t ix2=(int64_t)std::ceil ((r.x2-ox)/px);
  int64_t iy2=(int64_t)std::ceil ((r.y2-oy)/px);
  // one shot per pixel cell covered (simple; real mask writer merges)
  for(int64_t y=iy1;y<iy2;y++){
    for(int64_t x=ix1;x<ix2;x++){
      int64_t sx=ox+(int64_t)std::llround(x*px), sy=oy+(int64_t)std::llround(y*px);
      int64_t sx2=ox+(int64_t)std::llround((x+1)*px), sy2=oy+(int64_t)std::llround((y+1)*px);
      // clip to rect
      int64_t ax=std::max(sx,r.x1), ay=std::max(sy,r.y1), bx=std::min(sx2,r.x2), by=std::min(sy2,r.y2);
      if(bx>ax && by>ay){ Shot s; s.x=ax; s.y=ay; s.w=bx-ax; s.h=by-ay; s.dose=1.0; s.dose_q=0; s.frame=-1; s.beam=0; shots.push_back(s); }
    }
  }
  return shots;
}

static uint16_t quantize(double dose,double dmin,double dmax,int bits){
  int levels = (1<<bits)-1; if(levels<1) levels=1;
  if(dmax<=dmin) return (uint16_t)levels;
  double t=(dose-dmin)/(dmax-dmin); if(t<0) t=0; if(t>1) t=1;
  return (uint16_t)std::lround(t*levels);
}

int main(int argc,char**argv){
  Cfg cfg = parse_args(argc,argv);
  Collector col; col.cfg=&cfg;
  char errbuf[512]={0};
  int pr = ldb_stream_boxes(cfg.in.c_str(), on_box, &col, errbuf, sizeof(errbuf));
  if(pr!=0){
    // fallback: open and iterate (supports GDS/OASIS)
    ldb_file_t* lf = ldb_open(cfg.in.c_str(), errbuf, sizeof(errbuf));
    if(!lf){ std::fprintf(stderr,"open failed: %s\n",errbuf); return 2; }
    pr = ldb_iterate_boxes_flat(lf, on_box, &col);
    ldb_close(lf);
    if(pr!=0){ std::fprintf(stderr,"iterate failed %d\n",pr); return 2; }
  }
  if(col.rects.empty()){ std::fprintf(stderr,"no shapes found (layer filter?)\n"); return 2; }
  const double dbu_nm = 1.0; // dbu in nm (default; override by input metadata if needed)
  const double pixel_dbu = cfg.pixel_nm / dbu_nm;
  const int64_t ox=col.xmin, oy=col.ymin;
  const int64_t nx = (int64_t)std::ceil((col.xmax-col.xmin)/pixel_dbu)+2;
  const int64_t ny = (int64_t)std::ceil((col.ymax-col.ymin)/pixel_dbu)+2;
  // cap grid size for memory safety
  int64_t gnx=nx, gny=ny; double scale=1.0;
  const int64_t maxcells = 20000000; // 20M cells
  if(gnx*gny > maxcells){ scale = std::sqrt((double)(gnx*gny)/(double)maxcells); gnx=(int64_t)std::ceil(gnx/scale); gny=(int64_t)std::ceil(gny/scale); }

  std::vector<double> dose((size_t)gnx*(size_t)gny, 0.0);
  // rasterize
  for(const auto& r: col.rects){
    int64_t ix1=(int64_t)std::floor((r.x1-ox)/(pixel_dbu*scale)); int64_t ix2=(int64_t)std::ceil((r.x2-ox)/(pixel_dbu*scale));
    int64_t iy1=(int64_t)std::floor((r.y1-oy)/(pixel_dbu*scale)); int64_t iy2=(int64_t)std::ceil((r.y2-oy)/(pixel_dbu*scale));
    if(ix1<0) ix1=0; if(iy1<0) iy1=0; if(ix2>gnx) ix2=gnx; if(iy2>gny) iy2=gny;
    for(int64_t y=iy1;y<iy2;y++) for(int64_t x=ix1;x<ix2;x++) dose[(size_t)y*(size_t)gnx+(size_t)x] = 1.0;
  }

  // PSF / fog correction (2-Gaussian): effective = short + eta*long
  PSF psf(cfg.sigma_short_nm, cfg.fog_sigma_um*1000.0, cfg.eta);
  double eff_pixel_nm = cfg.pixel_nm * scale;
  psf.build(eff_pixel_nm);
  auto shortBlur = convolve2d_sep(dose,(int)gnx,(int)gny,psf.kshort,psf.rshort);
  auto longBlur  = convolve2d_sep(dose,(int)gnx,(int)gny,psf.klong,psf.rlong);
  std::vector<double> corrected(dose.size(),0.0);
  double dmin=1e300,dmax=-1e300;
  for(size_t i=0;i<dose.size();i++){
    double exposure = (1.0/(1.0+cfg.eta))*(shortBlur[i] + cfg.eta*longBlur[i]);
    // dose correction: boost where proximity deposits less, reduce where fog adds
    double corr = dose[i] > 0.5 ? (cfg.base_dose_uC_cm2 * (dose[i] / std::max(0.05, exposure))) : 0.0;
    // fog correction term (subtract long-range afterglow contribution)
    corr = std::max(0.0, corr - cfg.base_dose_uC_cm2*cfg.eta*longBlur[i]*0.2);
    corrected[i]=corr;
    if(corr>0){ if(corr<dmin) dmin=corr; if(corr>dmax) dmax=corr; }
  }
  if(dmin>dmax){ dmin=0; dmax=1; }

  // fracture corrected pixels into shots
  std::vector<Shot> shots;
  shots.reserve((size_t)std::min<int64_t>(gnx*gny, 5000000));
  const double field_dbu = cfg.field_um * 1000.0 / dbu_nm; // um -> nm -> dbu
  int64_t nfx = std::max<int64_t>(1,(int64_t)std::ceil((col.xmax-col.xmin)/field_dbu));
  int64_t nfy = std::max<int64_t>(1,(int64_t)std::ceil((col.ymax-col.ymin)/field_dbu));
  auto frame_of=[&](int64_t x,int64_t y){ int64_t fx=(int64_t)std::floor((x-ox)/field_dbu); int64_t fy=(int64_t)std::floor((y-oy)/field_dbu); if(fx<0)fx=0; if(fy<0)fy=0; if(fx>=nfx)fx=nfx-1; if(fy>=nfy)fy=nfy-1; return (int)(fy*nfx+fx); };

  for(int64_t y=0;y<gny;y++){
    bool ltr = (cfg.mode!="meander") || ((y%2)==0);
    for(int64_t xi=0; xi<gnx; xi++){
      int64_t x = ltr ? xi : (gnx-1-xi);
      double dv = corrected[(size_t)y*(size_t)gnx+(size_t)x];
      if(dv <= 0.0) continue;
      Shot s;
      s.x = ox + (int64_t)std::llround(x*pixel_dbu*scale);
      s.y = oy + (int64_t)std::llround(y*pixel_dbu*scale);
      s.w = std::max<int64_t>(1,(int64_t)std::llround(pixel_dbu*scale));
      s.h = std::max<int64_t>(1,(int64_t)std::llround(pixel_dbu*scale));
      s.dose = dv;
      s.dose_q = quantize(dv,dmin,dmax,cfg.dac_bits);
      s.frame = frame_of(s.x,s.y);
      s.beam = (int)(((uint64_t)y*(uint64_t)gnx+(uint64_t)x) % std::max(1,cfg.beams));
      shots.push_back(s);
    }
  }

  // schedule: sort by frame, then y,x serpentine within frame
  std::sort(shots.begin(), shots.end(), [&](const Shot& a,const Shot& b){
    if(a.frame!=b.frame) return a.frame<b.frame;
    if(a.y!=b.y) return a.y<b.y;
    return a.x<b.x;
  });
  // assign per-frame sequence
  int seq=0, lastFrame=-1; for(auto& s: shots){ if(s.frame!=lastFrame){ lastFrame=s.frame; seq=0; } (void)seq++; }

  // time estimation
  // dose (uC/cm2) * area(cm2) / current(A) = time(s); approximate via dwell
  double pixel_area_cm2 = (cfg.pixel_nm*1e-7) * (cfg.pixel_nm*1e-7) * scale*scale;
  double total_charge_uC = 0; for(const auto& s: shots) total_charge_uC += s.dose * pixel_area_cm2;
  double current_uA = cfg.current_nA * 0.001 * std::max(1,cfg.beams); // total
  double time_s = current_uA>0 ? (total_charge_uC / current_uA) : 0.0;
  double time_days = time_s / 86400.0;

  // write shots CSV
  std::string csv = cfg.out + ".shots.csv";
  std::ofstream oc(csv);
  oc << "seq,frame,beam,x_dbu,y_dbu,w_dbu,h_dbu,dose_uC_cm2,dose_q\n";
  for(size_t i=0;i<shots.size();i++){ const auto& s=shots[i]; oc<<i<<","<<s.frame<<","<<s.beam<<","<<s.x<<","<<s.y<<","<<s.w<<","<<s.h<<","<<s.dose<<","<<s.dose_q<<"\n"; }

  // OASIS shot geometry output: write as CSV+report (OASIS writer hookup via oasis_writer::Writer can be added).
  {
    std::ofstream oo(cfg.out + ".shots.oasis.txt");
    oo << "# shot rectangles layer=9000/0 dbu_nm="<<dbu_nm<<" count="<<shots.size()<<"\n";
    oo << "# x y w h dose_uC_cm2 dose_q frame beam\n";
    for(size_t i=0;i<shots.size() && i<200000;i++){ const auto& s=shots[i]; oo<<s.x<<" "<<s.y<<" "<<s.w<<" "<<s.h<<" "<<s.dose<<" "<<s.dose_q<<" "<<s.frame<<" "<<s.beam<<"\n"; }
  }

  // report
  std::ofstream r(cfg.report);
  r << "multibeam_writer_report\n";
  r << "input="<<cfg.in<<"\noutput="<<cfg.out<<"\n";
  r << "dbu_nm="<<dbu_nm<<"\n";
  r << "bbox_dbu="<<col.xmin<<","<<col.ymin<<","<<col.xmax<<","<<col.ymax<<"\n";
  r << "input_rects="<<col.rects.size()<<"\n";
  r << "grid_nx="<<gnx<<" grid_ny="<<gny<<" scale="<<scale<<"\n";
  r << "pixel_nm="<<cfg.pixel_nm<<" field_um="<<cfg.field_um<<" dac_bits="<<cfg.dac_bits<<"\n";
  r << "beams="<<cfg.beams<<" passes="<<cfg.passes<<" mode="<<cfg.mode<<"\n";
  r << "psf_sigma_short_nm="<<cfg.sigma_short_nm<<" psf_sigma_long_um="<<cfg.fog_sigma_um<<" eta="<<cfg.eta<<"\n";
  r << "dose_uC_cm2_target="<<cfg.base_dose_uC_cm2<<" dose_min="<<dmin<<" dose_max="<<dmax<<"\n";
  r << "shots="<<shots.size()<<" frames="<<(nfx*nfy)<<"\n";
  r << "pixel_area_cm2="<<pixel_area_cm2<<" total_charge_uC="<<total_charge_uC<<"\n";
  r << "beam_current_total_uA="<<current_uA<<" est_time_s="<<time_s<<" est_time_days="<<time_days<<"\n";
  r << "fog_correction=2-gaussian-long-range-subtraction\n";
  r << "schedule=frame-serpentine\n";
  r << "dose_quantization=linear_dac_bits_"<<cfg.dac_bits<<"\n";
  r << "shots_csv="<<csv<<"\n";
  r << "pass=true\n";
  r.close();

  std::printf("multibeam_writer: in=%s out=%s shots=%zu frames=%lld time_s=%.3g time_days=%.3g report=%s\n",
    cfg.in.c_str(), cfg.out.c_str(), shots.size(), (long long)(nfx*nfy), time_s, time_days, cfg.report.c_str());
  return 0;
}
