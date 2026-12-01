\ An infeasible plan: "facetgrind iis" names the rows that cannot hold together.
Minimize
 cost: 3 cut + 2 polish + 4 set
Subject To
 wheel_hours: 2 cut + 3 polish <= 40
 bench_hours: cut + polish + 2 set <= 30
 orders: cut + polish >= 14
 finish: polish - 0.5 cut >= 2
 setting: set >= 4
 rush: 5 cut + 4 polish >= 80
 floor: cut + set <= 25
Bounds
 polish <= 9
End
