# Unit tests for distance routine edge cases and helper function validation
gap> START_TEST("edge_cases.tst");
gap> CheckErr := function(fn)
>   local old, nopts, res;
>   old := BreakOnError;
>   nopts := Length(OptionsStack);
>   BreakOnError := false;
>   res := CALL_WITH_CATCH(fn, []);
>   BreakOnError := old;
>   while Length(OptionsStack) > nopts do
>     PopOptions();
>   od;
>   return res[1];
> end;;

# 1. DistRandStab on GF(3) and GF(5) with omitted : field (Audit 1.5)
gap> F3 := GF(3);; x3 := Indeterminate(F3, "x");;
gap> mat5 := QDR_DoCirc(One(F3) * (1 + x3^3 - x3^5 - x3^6), 4, 10, F3);;
gap> DistRandStab(mat5, 100, 0, 0);
3
gap> DistRandStab(mat5, 100, 0, 2);
3
gap> F5 := GF(5);;
gap> H5 := One(F5) * [[1,0,-1,0, 0,0, 0,0],
>                     [0,0, 0,0, 1,0,-1,0],
>                     [0,1, 0,1, 0,1, 0,1]];;
gap> DistRandStab(H5, 100, 0, 0);
2

# Incompatible : field in DistRandStab
gap> CheckErr(function() DistRandStab(mat5, 10, 0 : field := GF(2)); end);
Error, DistRandStab: matrix entries are not in field GF(2)
false

# 2. DistRandCSS on GF(5) with omitted : field, plus mismatched cols / char errors
gap> Hx5 := One(F5) * [[1,-1,0,0],[0,0,1,-1]];;
gap> Hz5 := One(F5) * [[1,1,1,1]];;
gap> DistRandCSS(Hz5, Hx5, 100, 0, 2);
2
gap> CheckErr(function() DistRandCSS(One(GF(2))*[[1,1,0]], One(GF(2))*[[1,1,0,0]], 10, 0); end);
Error, DistRandCSS: column count mismatch: HX=3, HZ=4
false
gap> CheckErr(function() DistRandCSS(One(GF(2))*[[1,1]], One(GF(3))*[[1,2]], 10, 0); end);
Error, DistRandCSS: characteristic mismatch: HX=2, HZ=3
false
gap> CheckErr(function() DistRandCSS(Hz5, Hx5, 10, 0 : field := GF(2)); end);
Error, DistRandCSS: HX entries are not in field GF(2)
false

# 3. k = 0 codes return infinity across all debug flags and : maxav
gap> K0X := One(GF(2)) * [[1,1]];;
gap> K0Z := One(GF(2)) * [[1,1]];;
gap> [DistRandCSS(K0X, K0Z, 50, 0, 0),
>     DistRandCSS(K0X, K0Z, 50, 0, 4),
>     DistRandCSS(K0X, K0Z, 50, 0, 8),
>     DistRandCSS(K0X, K0Z, 50, 0, 0 : maxav := 5),
>     DistRandCSS(K0X, K0Z, 50, 3, 0)];
[ infinity, infinity, infinity, infinity, infinity ]
gap> DistRandCSS(K0X, K0Z, 50, 0, 1);
[[2,0,infinity]];  Field: GF(2)
infinity
gap> K0S := One(GF(2)) * [[1,0,1,0],[0,1,0,1]];;
gap> [DistRandStab(K0S, 50, 0, 0),
>     DistRandStab(K0S, 50, 0, 4),
>     DistRandStab(K0S, 50, 0, 8),
>     DistRandStab(K0S, 50, 0, 0 : maxav := 5)];
[ infinity, infinity, infinity, infinity ]
gap> DistRandStab(K0S, 50, 0, 1);
[[2,0,infinity]];  Field: GF(2)
infinity

# 4. Full-rank HX / HZ, rank-0 matrices, empty matrices (Issue #48)
# rank(HZ) = 0 -> classical distance of ker(HX) (repetition code [[3,1,3]])
gap> Hrep := One(GF(2)) * [[1,1,0],[0,1,1]];;
gap> DistRandCSS(Hrep, [], 50, 0, 2);
3
gap> DistRandCSS(Hrep, One(GF(2))*[[0,0,0]], 50, 0, 2);
3

# rank(HX) = 0 and rank(HZ) < n -> exact dZ = 1 (-1 if mindist >= 1)
gap> DistRandCSS([], Hrep, 50, 0, 0);
1
gap> DistRandCSS([], Hrep, 50, 1, 0);
-1
gap> DistRandCSS(One(GF(2))*[[0,0,0]], Hrep, 50, 0, 0);
1
gap> DistRandCSS([], Hrep, 50, 0, 8);
<n>=1.
1

# rank(HX) = 0 and rank(HZ) = n -> k = 0 -> infinity
gap> DistRandCSS([], One(GF(2))*[[1,0],[0,1]], 50, 0, 0);
infinity

# Full-rank HX -> k = 0 -> infinity
gap> DistRandCSS(One(GF(2))*[[1,0],[0,1]], [], 50, 0, 0);
infinity

# Both HX and HZ empty -> error
gap> CheckErr(function() DistRandCSS([], [], 10, 0); end);
Error, DistRandCSS: at least one of HX or HZ must be non-empty
false

# DistRandStab: G = [], rank(G) = 0, odd columns
gap> CheckErr(function() DistRandStab([], 10, 0); end);
Error, DistRandStab: generator matrix G must be non-empty
false
gap> CheckErr(function() DistRandStab(One(GF(2))*[[1,0,1]], 10, 0); end);
Error, DistRandStab: G must have an even number of columns, got 3
false
gap> DistRandStab(One(GF(2))*[[0,0,0,0]], 50, 0, 0);
1
gap> DistRandStab(One(GF(2))*[[0,0,0,0]], 50, 1, 0);
-1

# 5. num = 0 and debug >= 16 / negative debug / negative num
gap> [DistRandCSS(Hz5, Hx5, 0, 0, 0),
>     DistRandCSS(Hz5, Hx5, 0, 0, 8),
>     DistRandStab(H5, 0, 0, 0),
>     DistRandStab(H5, 0, 0, 8)];
[ 5, 5, 5, 5 ]
gap> DistRandCSS(Hz5, Hx5, 0, 0, 1);
0 rounds of 0 were made.
Minimum weight vector found 0 times
[[4,1,5]];  Field: GF(5)
5
gap> DistRandStab(H5, 0, 0, 1);
0 rounds of 0 were made.
Minimum weight vector found 0 times
[[4,1,5]];  Field: GF(5)
5
gap> DistRandCSS(Hz5, Hx5, 50, 0, 16);
2
gap> DistRandStab(H5, 50, 0, 16);
2
gap> CheckErr(function() DistRandCSS(Hz5, Hx5, 10, 0, -1); end);
Error, DistRandCSS: debug must be a non-negative integer, got -1
false
gap> CheckErr(function() DistRandStab(H5, -1, 0, 0); end);
Error, DistRandStab: num must be a non-negative integer, got -1
false

# 6. Helper function edge cases
gap> CheckErr(function() QDR_AverageCalc([]); end);
Error, QDR_AverageCalc: input must be a non-empty list
false
gap> QDR_WeightMat([]);
0
gap> QDR_WeightMat(One(GF(3))*[[1,0,2],[0,0,1]]);
3
gap> QDR_SymplVecWeight([], GF(2));
0
gap> QDR_SymplVecWeight(One(GF(3))*[0,0,1,0,0,2], GF(3));
2
gap> CheckErr(function() QDR_SymplVecWeight(One(GF(2))*[1,0,1], GF(2)); end);
Error, QDR_SymplVecWeight: vector must have even length, got 3
false
gap> CheckErr(function() QDR_SymplVecWeight(One(GF(3))*[0,0,1,0], GF(2)); end);
Error, QDR_SymplVecWeight: char 3 does not match field GF(2)
false
gap> QDR_MakeH([], GF(2));
[  ]
gap> QDR_MakeH(One(GF(3))*[[1,2,0,1]], GF(3)) = One(GF(3))*[[1,1,2,0]];
true
gap> CheckErr(function() QDR_MakeH(One(GF(2))*[[1,0,1]], GF(2)); end);
Error, QDR_MakeH: G has odd number of columns (3)
false
gap> QDR_DoCirc(One(F3)*(1 + x3), 0, 4, F3);
[  ]
gap> QDR_DoCirc(Zero(PolynomialRing(F3)), 2, 4, F3) = NullMat(2, 4, F3);
true
gap> CheckErr(function() QDR_DoCirc(One(F3)*(1 + x3^5), 2, 4, F3); end);
Error, QDR_DoCirc: polynomial has 6 coefficients, exceeding n=4
false
gap> CheckErr(function() QDR_DoCirc(One(F3)*(1 + x3), -1, 4, F3); end);
Error, QDR_DoCirc: m must be a non-negative integer, got -1
false
gap> CheckErr(function() QDR_DoCirc(One(F3)*(1 + x3), 2, 0, F3); end);
Error, QDR_DoCirc: n must be a positive integer, got 0
false
gap> CheckErr(function() QDR_ParsePolyStr(GF(2), ""); end);
Error, QDR_ParsePolyStr: polynomial string must be non-empty
false

# 7. Malformed matrix inputs rejected cleanly via IsMatrix + DimensionsMat
gap> CheckErr(function() QDR_WeightMat([[]]); end);
Error, QDR_WeightMat: argument must be a matrix
false
gap> CheckErr(function() QDR_WeightMat([[1,2], 3]); end);
Error, QDR_WeightMat: argument must be a matrix
false
gap> CheckErr(function() QDR_WeightMat(["ab", "cd"]); end);
Error, QDR_WeightMat: argument must be a matrix
false
gap> CheckErr(function() QDR_MakeH([[]], GF(2)); end);
Error, QDR_MakeH: first argument must be a matrix
false
gap> CheckErr(function() QDR_MakeH([[1,2], 3], GF(2)); end);
Error, QDR_MakeH: first argument must be a matrix
false
gap> CheckErr(function() QDR_MakeH(["ab", "cd"], GF(2)); end);
Error, QDR_MakeH: first argument must be a matrix
false
gap> CheckErr(function() DistRandCSS([[]], [], 10, 0); end);
Error, DistRandCSS: HX must be a matrix
false
gap> CheckErr(function() DistRandCSS([[1,2], 3], [], 10, 0); end);
Error, DistRandCSS: HX must be a matrix
false
gap> CheckErr(function() DistRandCSS(["ab", "cd"], [], 10, 0); end);
Error, DistRandCSS: HX must be a matrix
false
gap> CheckErr(function() DistRandStab([[]], 10, 0); end);
Error, DistRandStab: G must be a matrix
false
gap> CheckErr(function() DistRandStab([[1,2], 3], 10, 0); end);
Error, DistRandStab: G must be a matrix
false
gap> CheckErr(function() DistRandStab(["ab", "cd"], 10, 0); end);
Error, DistRandStab: G must be a matrix
false
gap> STOP_TEST("edge_cases.tst", 1);
