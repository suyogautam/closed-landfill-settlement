sites.csv: one row per landfill with good radar data (109).
  depth      waste thickness H in metres (mostly a lower limit). Use only rows where usable = True (97).
  speed      sinking rate along the radar line of sight, mm/yr. Multiply by 1.3 for vertical.
  noise      uncertainty of speed, mm/yr
  age        years since closure at the middle of the radar record
  waste_age  years since the middle of the filling period
  C_LT       1.3 * speed/1000 * waste_age * ln(10) / depth
  r, r_core, r_edge   correlation of thickness and speed inside the landfill: all pixels, without the outer 60 m, same distance from the edge
  b          exponent in speed = A * thickness^b inside the landfill
  v1, v2     speed in the first and second half of the record, at decimal years m1 and m2; dnoise is the noise of v2 - v1

pixels.csv.gz: one row per 30 m radar pixel.
  id         landfill
  speed      mm/yr along the line of sight (empty = no usable signal)
  thick      waste thickness in metres
  edge       distance from the landfill edge in metres
