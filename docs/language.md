# The modelling language

A `.fgm` file is a list of declarations, each ended by a semicolon. `#` starts a comment. Everything is
evaluated in rational arithmetic: `0.1` means one tenth.

## Sets

```
set I := 1..5;
set J := 0..20 by 4;
set F := {red, green, "dark blue"};
set E := {i in I, j in I: i < j and not (i = 2)};
set G := {(1, a), (2, b)};
set H := F union {white} diff {red};       # also inter
```

Members are numbers or symbols. Members of size two or more are tuples and are bound with `(i, j) in E`.

## Parameters

```
param n := 12;
param cost {F} := red 3, green 4.5, "dark blue" 1;
param dist {I, F} default 0 := 1 red 7, 2 green 9;
param table {I, F}:
      red  green :=
  1    3     4
  2    5     6;
param square {i in I} := i ^ 2;
```

With named indices the value is an expression; with bare sets it is data.

## Variables

```
var x;                       # continuous, at least 0
var y free;                  # no bounds
var z {i in I} >= 1 <= cost_limit[i] integer;
var b {E} binary;
```

A variable is nonnegative unless it is declared `free` or given a lower bound.

## Objective and constraints

```
minimize total: sum{i in I} c[i] * z[i] + 3;
subject to cap {f in F: f != red}: sum{i in I} dist[i, f] * z[i] <= 10;
subject to band: 2 <= x + y <= 8;
```

The objective may contain products of two variables and squares; that makes the problem a QP. Without an
objective the model is a feasibility problem.

## Expressions

`+ - * / mod ^`, `sum{..} term`, `prod{..} term`, `min{..} term`, `max{..} term`, `abs floor ceil round sqrt
min(a, b) max(a, b) card(S)`, `if condition then a else b`. `sqrt` rounds down to twelve decimals so that the
model stays rational. Conditions use `< <= = != >= >`, `and or not`, `in`, `not in`.
`sum` takes the product that follows it: write parentheses around a sum of terms.

## Lazy tours

```
lazy tour go over CITIES;
```

`go` is an edge variable with two subscripts over `CITIES`. Every proper subset of the cities has to be left by
at least two chosen edges. The rows are added when a solution breaks them.

## Generated columns

```
subject to met {w in W}: generated >= demand[w];

generate pattern integer cost 1 {
  var cut {W} integer <= 5;
  subject to fits: sum{w in W} width[w] * cut[w] <= roll;
  enters met {w in W}: cut[w];
}
```

The block describes one family of columns: the points of the pricing problem, their cost and their coefficients
in the rows of the outer model. `generated` stands for a row that so far has no variables of its own.

## Errors

Messages give the file, line and column: `plan.fgm:7:13: unknown name 'widht', did you mean 'width'?`
