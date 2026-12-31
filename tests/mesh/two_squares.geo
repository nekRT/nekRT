SetFactory("OpenCASCADE");

Rectangle(1) = {0, 0, 0, 1, 1, 0};
Rectangle(2) = {1, 0, 0, 1, 1, 0};

BooleanFragments{ Surface{1, 2}; Delete; }{}

Physical Curve("boundary:outer_wall", 8) = {3, 4, 1, 5, 6, 7};
Physical Surface("region:left_region", 9) = {1};
Physical Surface("region:right_region", 10) = {2};

