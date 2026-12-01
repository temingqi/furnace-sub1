// Coordinates and geometry parameters are in metres.
shaft_diameter_m = 7;
shaft_height_m = 7.9;
central_air_radius_m = 0.12;
fluidized_feed_radius_m = 0.31;
process_air_radius_m = 0.55;
inlet_mesh_size_m = 0.07;
wall_mesh_size_m = 0.55;

SetFactory("Built-in");

// Three coplanar concentric inlet patches on the roof of a cylindrical gas domain.
radii[] = {central_air_radius_m, fluidized_feed_radius_m, process_air_radius_m,
          shaft_diameter_m / 2};
roof_center = newp;
Point(roof_center) = {0, 0, shaft_height_m, inlet_mesh_size_m};
bottom_center = newp;
Point(bottom_center) = {0, 0, 0, wall_mesh_size_m};

For ring In {0:3}
  point_size = inlet_mesh_size_m;
  If (ring == 3)
    point_size = wall_mesh_size_m;
  EndIf
  For quadrant In {0:3}
    i = 4 * ring + quadrant;
    theta = Pi * quadrant / 2;
    roof_point[i] = newp;
    Point(roof_point[i]) = {radii[ring] * Cos(theta), radii[ring] * Sin(theta),
                            shaft_height_m, point_size};
  EndFor
  For quadrant In {0:3}
    i = 4 * ring + quadrant;
    next = 4 * ring + (quadrant + 1) % 4;
    roof_arc[i] = newl;
    Circle(roof_arc[i]) = {roof_point[i], roof_center, roof_point[next]};
  EndFor
  k = 4 * ring;
  roof_loop[ring] = newll;
  Curve Loop(roof_loop[ring]) = {roof_arc[k], roof_arc[k + 1], roof_arc[k + 2], roof_arc[k + 3]};
EndFor

radius = shaft_diameter_m / 2;
For quadrant In {0:3}
  theta = Pi * quadrant / 2;
  bottom_point[quadrant] = newp;
  Point(bottom_point[quadrant]) = {radius * Cos(theta), radius * Sin(theta), 0, wall_mesh_size_m};
  vertical[quadrant] = newl;
  Line(vertical[quadrant]) = {bottom_point[quadrant], roof_point[12 + quadrant]};
EndFor
For quadrant In {0:3}
  next = (quadrant + 1) % 4;
  bottom_arc[quadrant] = newl;
  Circle(bottom_arc[quadrant]) = {bottom_point[quadrant], bottom_center, bottom_point[next]};
  side_loop = newll;
  Curve Loop(side_loop) = {bottom_arc[quadrant], vertical[next],
                          -roof_arc[12 + quadrant], -vertical[quadrant]};
  side[quadrant] = news;
  Surface(side[quadrant]) = {side_loop};
EndFor

bottom_loop = newll;
Curve Loop(bottom_loop) = {bottom_arc[]};
bottom = news;
Plane Surface(bottom) = {bottom_loop};
central_air = news;
Plane Surface(central_air) = {roof_loop[0]};
fluidized_feed = news;
Plane Surface(fluidized_feed) = {roof_loop[1], -roof_loop[0]};
process_air = news;
Plane Surface(process_air) = {roof_loop[2], -roof_loop[1]};
roof_wall = news;
Plane Surface(roof_wall) = {roof_loop[3], -roof_loop[2]};

shell = newsl;
Surface Loop(shell) = {-bottom, side[], central_air, fluidized_feed, process_air, roof_wall};
gas = newv;
Volume(gas) = {shell};

Physical Surface("inlet_central_air", 11) = {central_air};
Physical Surface("inlet_process_air", 12) = {process_air};
Physical Surface("inlet_fluidizing_air_particles", 13) = {fluidized_feed};
Physical Surface("shaft_wall", 21) = {side[], roof_wall};
Physical Surface("outlet_shaft_bottom", 31) = {bottom};
Physical Volume("gas_domain", 100) = {gas};

Mesh.MshFileVersion = 4.1;
Mesh.ElementOrder = 1;
Mesh.Binary = 0;
