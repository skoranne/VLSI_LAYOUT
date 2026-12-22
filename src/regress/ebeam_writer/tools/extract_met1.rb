# extract_met1.rb - flatten + merge one layer of a GDS/OASIS and write it as non-overlapping rectangles.
#   klayout -b -r extract_met1.rb -rd in=design.oas -rd out=met1.rects -rd layer=68 -rd dtype=20 [-rd threads=4]
# KLayout 0.27 (system /usr/bin/klayout, Ruby through RBA::).  Output (little-endian binary):
#   header  "MBWRECT1" (8 bytes), int64 n, int64 xmin ymin xmax ymax (die bbox, dbu), float64 dbu_um
#   then n records of 4 x int32 (xlo ylo xhi yhi) in dbu.  The merged region is decomposed into
#   horizontal trapezoids, which are rectangles for Manhattan input; a non-Manhattan piece is
#   replaced by its bounding box and counted (reported on stdout).
$in ||= nil; $out ||= nil
raise "need -rd in=... -rd out=..." unless $in && $out
lay = ($layer || "68").to_i; dt = ($dtype || "20").to_i
ly = RBA::Layout.new
t0 = Time.now
ly.read($in)
top = ly.top_cell
li = ly.find_layer(lay, dt)
raise "layer #{lay}/#{dt} not found" unless li
bb = top.bbox
STDERR.puts "read #{$in} in #{Time.now - t0}s top=#{top.name} bbox=#{bb} dbu=#{ly.dbu}"
r = RBA::Region.new(top.begin_shapes_rec(li))
r.threads = ($threads || "4").to_i
n0 = r.count
m = r.merged
STDERR.puts "shapes=#{n0} merged_polygons=#{m.count} t=#{Time.now - t0}s"
recs = []; nonman = 0
m.each do |p|
  if p.is_box?
    b = p.bbox; recs << b.left << b.bottom << b.right << b.top
  else
    p.decompose_trapezoids(RBA::Polygon::TD_htrapezoids).each do |q|
      b = q.bbox
      if q.is_box? then recs << b.left << b.bottom << b.right << b.top
      else nonman += 1; recs << b.left << b.bottom << b.right << b.top end
    end
  end
end
n = recs.size / 4
File.open($out, "wb") do |f|
  f.write("MBWRECT1")
  f.write([n, bb.left, bb.bottom, bb.right, bb.top].pack("q<5"))
  f.write([ly.dbu].pack("E"))
  f.write(recs.pack("l<*"))
end
area = m.area
puts "EXTRACT layer=#{lay}/#{dt} top=#{top.name} bbox=#{bb.left},#{bb.bottom},#{bb.right},#{bb.top} dbu_um=#{ly.dbu} shapes=#{n0} merged=#{m.count} rects=#{n} nonmanhattan=#{nonman} area_dbu2=#{area} t_s=#{(Time.now - t0).round(1)}"
