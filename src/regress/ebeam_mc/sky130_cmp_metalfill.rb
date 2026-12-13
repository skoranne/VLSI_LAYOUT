# SKY130 CMP density check + dummy metal fill (KLayout 0.27.8 Ruby / RBA API)
# Usage: klayout -b -r sky130_cmp_metalfill.rb -rd in=design.mag -rd out=/tmp/out.gds -rd report=/tmp/rpt.txt
require 'fileutils'
infile = $in || '/scratch1/skoranne/OSS_EDA_TOOLS/DESIGNS/MW4x4_FLAT_DATA/MW4x4_FLAT.mag'
outfile = $out || '/tmp/sky130_metalfill.gds'
repfile = $report || '/tmp/sky130_cmp_report.txt'
window_um = ($window || '100.0').to_f
min_d = ($min_d || '0.20').to_f
max_d = ($max_d || '0.80').to_f
target = ($target || '0.35').to_f

ly = RBA::Layout.new
ly.read(infile)
top = ly.top_cell
dbu = ly.dbu
bbox = top.bbox
w = bbox.width * dbu
h = bbox.height * dbu
lines = []
lines << "design=#{infile}"
lines << "dbu=#{dbu} bbox_um=#{'%.4f'%w}x#{'%.4f'%h} area_um2=#{'%.4f'%(w*h)}"
lines << "window_um=#{window_um} min=#{min_d} max=#{max_d} target=#{target}"

metal_names = ['met1','met2','met3','met4','met5','li1']
fill_info = []
ly.layer_indices.each do |li|
  info = ly.get_info(li)
  name = info.name.to_s
  next unless metal_names.any? { |k| name.downcase.include?(k) }
  region = RBA::Region.new(top.begin_shapes_rec(li))
  area_um2 = region.area * dbu * dbu
  dens = (w*h > 0) ? (area_um2/(w*h)) : 0.0
  status = (dens >= min_d && dens <= max_d) ? 'PASS' : 'FAIL'
  lines << "layer=#{name} area_um2=#{'%.4f'%area_um2} global_density=#{'%.4f'%dens} #{status}"
  # window scan
  nx = [1,(w/window_um).ceil].max
  ny = [1,(h/window_um).ceil].max
  bad=0; total=0; worst=1.0; best=0.0
  (0...ny).each do |iy|
    (0...nx).each do |ix|
      x0 = bbox.left*dbu + ix*window_um; y0 = bbox.bottom*dbu + iy*window_um
      x1 = [bbox.left*dbu + (ix+1)*window_um, bbox.right*dbu].min
      y1 = [bbox.bottom*dbu + (iy+1)*window_um, bbox.top*dbu].min
      wa = [0.0,x1-x0].max * [0.0,y1-y0].max
      next if wa <= 0
      win = RBA::Box.new((x0/dbu).to_i,(y0/dbu).to_i,(x1/dbu).to_i,(y1/dbu).to_i)
      r = region & RBA::Region.new(win)
      da = r.area * dbu * dbu
      d = da/wa
      total += 1
      bad += 1 if (d < min_d || d > max_d)
      worst = d if d < worst
      best = d if d > best
    end
  end
  lines << "  windows=#{total} bad=#{bad} worst=#{'%.4f'%worst} best=#{'%.4f'%best}"
  if dens < min_d
    fill_info << [li, name, region, dens]
  end
end

# Dummy metal fill generation for under-density layers
outly = RBA::Layout.new
outly.dbu = dbu
top2 = outly.create_cell('TOP')
fill_info.each do |li,name,region,dens|
  info = ly.get_info(li)
  orig_layer = outly.layer(info.layer, info.datatype)
  fill_layer = outly.layer(info.layer, 99)
  region.each { |p| top2.shapes(orig_layer).insert(p) }
  keepout = region.sized((0.5/dbu).to_i)
  tile = 2.0; gap = 0.5; step = tile+gap
  fill = RBA::Region.new
  nyg = [1,(h/step).ceil].max; nxg=[1,(w/step).ceil].max
  (0...nyg).each do |iy|
    (0...nxg).each do |ix|
      x0 = bbox.left*dbu + ix*step; y0 = bbox.bottom*dbu + iy*step
      fill.insert(RBA::Box.new((x0/dbu).to_i,(y0/dbu).to_i,((x0+tile)/dbu).to_i,((y0+tile)/dbu).to_i))
    end
  end
  fill = fill & RBA::Region.new(bbox)
  fill = fill - keepout
  fa = fill.area * dbu * dbu
  new_dens = (region.area*dbu*dbu + fa)/(w*h)
  fill.each { |p| top2.shapes(fill_layer).insert(p) }
  lines << "metalfill layer=#{name} before=#{'%.4f'%dens} fill_area_um2=#{'%.4f'%fa} after=#{'%.4f'%new_dens} fill_layer=#{info.layer}/99"
end
outly.write(outfile)
lines << "metalfill_out=#{outfile}"
File.open(repfile,'w') { |f| f.puts(lines.join("\n")) }
puts lines.join("\n")
