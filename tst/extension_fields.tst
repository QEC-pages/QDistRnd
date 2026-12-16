# Unit tests for extension fields, VectorInt/PowerInt/AdditiveInt formats,
# non-Conway / non-primitive polynomials, tower fields, and legacy warnings.
gap> START_TEST("extension_fields.tst");
gap> tmpdir := DirectoryTemporary();;
gap> WriteRaw := function(name, content)
>   local fn, out;
>   fn := Filename(tmpdir, name);
>   out := OutputTextFile(fn, false);
>   SetPrintFormattingStatus(out, false);
>   PrintTo(out, content);
>   CloseStream(out);
>   return fn;
> end;;
gap> ReadRaw := function(fn)
>   local inp, txt;
>   inp := InputTextFile(fn);
>   txt := ReadAll(inp);
>   CloseStream(inp);
>   return txt;
> end;;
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
gap> CaptureWarns := function(fn)
>   local warns, oldLvl, oldBreak, nopts, res;
>   warns := [];
>   oldLvl := InfoLevel(InfoWarning);
>   oldBreak := BreakOnError;
>   nopts := Length(OptionsStack);
>   SetInfoLevel(InfoWarning, 1);
>   SetInfoHandler(InfoWarning, function(cls, lvl, list)
>     Add(warns, Concatenation(List(list, String)));
>   end);
>   BreakOnError := false;
>   res := CALL_WITH_CATCH(fn, []);
>   BreakOnError := oldBreak;
>   SetInfoHandler(InfoWarning, DefaultInfoHandler);
>   SetInfoLevel(InfoWarning, oldLvl);
>   while Length(OptionsStack) > nopts do
>     PopOptions();
>   od;
>   if not res[1] then
>     Error("CaptureWarns: unexpected error");
>   fi;
>   return [res[2], warns];
> end;;

# 1. QDR_ParsePolyStr: constants, valid forms, deterministic rejection of invalid syntax
gap> p1 := QDR_ParsePolyStr(GF(5), "1");;
gap> p0 := QDR_ParsePolyStr(GF(5), "0");;
gap> pm := QDR_ParsePolyStr(GF(5), "-1");;
gap> [IsPolynomial(p1), IsUnivariatePolynomial(p1), DegreeOfLaurentPolynomial(p1)];
[ true, true, 0 ]
gap> [IsPolynomial(p0), IsUnivariatePolynomial(p0), DegreeOfLaurentPolynomial(p0)];
[ true, true, -infinity ]
gap> [IsPolynomial(pm), DegreeOfLaurentPolynomial(pm), Value(pm, Zero(GF(5))) = 4 * One(GF(5))];
[ true, 0, true ]
gap> x5 := Indeterminate(GF(5), "x");;
gap> [QDR_ParsePolyStr(GF(5), "+x-1") = x5 - One(GF(5)),
>     QDR_ParsePolyStr(GF(5), "-x^2+1") = -x5^2 + One(GF(5)),
>     QDR_ParsePolyStr(GF(5), "x^0") = One(GF(5)) * x5^0,
>     QDR_ParsePolyStr(GF(5), "2*x^2-3*x+1") = 2*x5^2 - 3*x5 + One(GF(5))];
[ true, true, true, true ]
gap> CheckErr(function() QDR_ParsePolyStr(GF(5), "x^-1"); end);
Error, QDR_ParsePolyStr: invalid factor 'x^' in polynomial 'x^-1'
false
gap> CheckErr(function() QDR_ParsePolyStr(GF(5), "x^-2+1"); end);
Error, QDR_ParsePolyStr: invalid factor 'x^' in polynomial 'x^-2+1'
false
gap> CheckErr(function() QDR_ParsePolyStr(GF(5), "x^-1*x"); end);
Error, QDR_ParsePolyStr: invalid factor 'x^' in polynomial 'x^-1*x'
false
gap> CheckErr(function() QDR_ParsePolyStr(GF(5), "2^-1*x^2+x+1"); end);
Error, QDR_ParsePolyStr: invalid factor '2^' in polynomial '2^-1*x^2+x+1'
false
gap> x2 := Indeterminate(GF(2), "x");;
gap> CheckErr(function() QDR_ParsePolyStr(GF(2), "x2+1"); end);
Error, QDR_ParsePolyStr: invalid factor 'x2' in polynomial 'x2+1'
false
gap> CheckErr(function() QDR_ParsePolyStr(GF(5), "xx"); end);
Error, QDR_ParsePolyStr: invalid factor 'xx' in polynomial 'xx'
false
gap> CheckErr(function() QDR_ParsePolyStr(GF(5), "2x+1"); end);
Error, QDR_ParsePolyStr: invalid factor '2x' in polynomial '2x+1'
false
gap> CheckErr(function() QDR_ParsePolyStr(GF(5), "x^2^2"); end);
Error, QDR_ParsePolyStr: invalid factor 'x^2^2' in polynomial 'x^2^2'
false
gap> CheckErr(function() QDR_ParsePolyStr(GF(5), "x+"); end);
Error, QDR_ParsePolyStr: invalid polynomial syntax in 'x+'
false
gap> CheckErr(function() QDR_ParsePolyStr(GF(5), "--1"); end);
Error, QDR_ParsePolyStr: invalid polynomial syntax in '--1'
false
gap> CheckErr(function() QDR_ParsePolyStr(GF(5), "*"); end);
Error, QDR_ParsePolyStr: invalid polynomial syntax in '*'
false
gap> CheckErr(function() QDR_ParsePolyStr(GF(5), "x*"); end);
Error, QDR_ParsePolyStr: invalid polynomial syntax in 'x*'
false
gap> CheckErr(function() QDR_ParsePolyStr(GF(5), ""); end);
Error, QDR_ParsePolyStr: polynomial string must be non-empty
false
gap> CheckErr(function() QDR_ParsePolyStr(GF(5), "x^2 + 1"); end);
Error, QDR_ParsePolyStr: invalid character(s) [  ] in polynomial x^2 + 1
false
gap> CheckErr(function() QDR_ParsePolyStr(GF(5), "y^2+1"); end);
Error, QDR_ParsePolyStr: invalid character(s) [y] in polynomial y^2+1
false
gap> CheckErr(function() QDR_ParsePolyStr(5, "x^2+1"); end);
Error, QDR_ParsePolyStr: first argument must be a field, got 5
false

# 2. QDR_FieldHeaderStr: prime, extension, large, tower, non-Conway, : format
gap> QDR_FieldHeaderStr(GF(7));
"% Field: GF(7)"
gap> QDR_FieldHeaderStr(GF(7) : format := "PowerInt");
"% Field: GF(7) Format: PowerInt"
gap> QDR_FieldHeaderStr(GF(8));
"% Field: GF(2^3) PrimitiveP(x): x^3+x+1"
gap> QDR_FieldHeaderStr(GF(8) : format := "VectorInt");
"% Field: GF(2^3) PrimitiveP(x): x^3+x+1 Format: VectorInt"
gap> QDR_FieldHeaderStr(GF(8) : format := "PowerInt");
"% Field: GF(2^3) PrimitiveP(x): x^3+x+1 Format: PowerInt"
gap> QDR_FieldHeaderStr(GF(8) : format := "AdditiveInt");
"% Field: GF(2^3) Format: AdditiveInt"
gap> QDR_FieldHeaderStr(GF(7^4));
"% Field: GF(7^4) PrimitiveP(x): x^4-2*x^2-3*x+3"
gap> hdr720 := QDR_FieldHeaderStr(GF(7^20) : format := "VectorInt");;
gap> [StartsWith(hdr720, "% Field: GF(7^20) PrimitiveP(x): "),
>     EndsWith(hdr720, " Format: VectorInt"),
>     PositionSublist(hdr720, "\\\n") = fail];
[ true, true, true ]
gap> Ftower := GF(GF(4), 2);;
gap> QDR_FieldHeaderStr(Ftower);
"% Field: GF(2^4) PrimitiveP(x): x^4+x+1"
gap> QDR_FieldHeaderStr(Ftower : format := "VectorInt");
"% Field: GF(2^4) PrimitiveP(x): x^4+x+1 Format: VectorInt"
gap> x2 := Indeterminate(GF(2), "x");;
gap> Fnc := GF(GF(2), x2^5 + x2^4 + x2^3 + x2^2 + One(GF(2)));;
gap> QDR_FieldHeaderStr(Fnc);
"% Field: GF(2^5) PrimitiveP(x): x^5+x^2+1"
gap> CheckErr(function() QDR_FieldHeaderStr(GF(8) : format := "Bogus"); end);
Error, QDR_FieldHeaderStr: invalid option 'format'=Bogus (expected "AdditiveIn\
t", "PowerInt", or "VectorInt")
false

# 3. QDR_ProcessFieldHeader: ordering, defaults, options, polynomial validation
# Reordered keywords and trailing ignored tokens
gap> h1 := QDR_ProcessFieldHeader(
>   ["%", "Format:", "PowerInt", "Field:", "GF(8)",
>    "PrimitiveP(x):", "x^3+x+1", "extra", "comment"], fail);;
gap> [h1[1], h1[2], h1[3], h1[4] = PrimitiveRoot(GF(8))];
[ GF(2^3), 1, 1, true ]
gap> h2 := QDR_ProcessFieldHeader(
>   ["%", "Poly(x):", "x^4+x^3+x^2+x+1", "Field:", "GF(16)"], fail);;
gap> [h2[1], h2[3], Value(QDR_ParsePolyStr(GF(2), "x^4+x^3+x^2+x+1"), h2[4]) = Zero(GF(16))];
[ GF(2^4), 2, true ]
gap> h3 := QDR_ProcessFieldHeader(
>   ["%", "IrreducibleP(x):", "x^4+x^3+x^2+x+1", "Field:", "GF(2^4)",
>    "Format:", "VectorInt"], fail);;
gap> [h3[1], h3[3], h3[4] = h2[4]];
[ GF(2^4), 2, true ]

# Regular comment lines (including prose starting with Field/Format without colon)
gap> hReg := QDR_ProcessFieldHeader(
>   ["%", "Comment", "Field:", "GF(99)", "Format:", "Bogus"], GF(5));;
gap> hProse1 := QDR_ProcessFieldHeader(["%", "Field", "of", "GF(5)"], GF(5));;
gap> hProse2 := QDR_ProcessFieldHeader(["%", "Format", "of", "matrix"], GF(5));;
gap> [hReg[1], hReg[3], hProse1[1], hProse2[1]];
[ GF(5), 0, GF(5), GF(5) ]

# Default formats: AdditiveInt (0) for prime, VectorInt (2) for extension
gap> [QDR_ProcessFieldHeader(["%", "Field:", "GF(5)"], fail)[3],
>     QDR_ProcessFieldHeader(["%", "Field:", "GF(25)"], fail)[3]];
[ 0, 2 ]

# Prime field ignores polynomial keyword
gap> hPrimePoly := QDR_ProcessFieldHeader(
>   ["%", "Field:", "GF(5)", "PrimitiveP(x):", "x^2+1"], fail);;
gap> [hPrimePoly[1], hPrimePoly[2], hPrimePoly[3]];
[ GF(5), 1, 0 ]

# Option : format matching and mismatch
gap> QDR_ProcessFieldHeader(["%", "Field:", "GF(8)", "Format:", "PowerInt"],
>   fail : format := "PowerInt")[3];
1
gap> CheckErr(function()
>   QDR_ProcessFieldHeader(["%", "Field:", "GF(8)", "Format:", "PowerInt"],
>     fail : format := "VectorInt");
> end);
Error, QDR_ProcessFieldHeader: format mismatch: file='PowerInt' given='VectorI\
nt'

false
gap> CheckErr(function()
>   QDR_ProcessFieldHeader(["%", "Field:", "GF(8)", "Format:", "BadFmt"], fail);
> end);
Error, QDR_ProcessFieldHeader: invalid file format 'BadFmt' (expected "Additiv\
eInt", "PowerInt", or "VectorInt")

false
gap> CheckErr(function()
>   QDR_ProcessFieldHeader(["%", "Field:", "GF(8)"], fail : format := "BadFmt");
> end);
Error, QDR_ProcessFieldHeader: invalid option 'format'=BadFmt (expected "Addit\
iveInt", "PowerInt", or "VectorInt")

false

# Polynomial validation: constant, zero, non-monic, reducible, wrong degree,
# non-primitive with PrimitiveP(x):, IrreducibleP(x):/Poly(x): with PowerInt
gap> CheckErr(function()
>   QDR_ProcessFieldHeader(["%", "Field:", "GF(8)", "PrimitiveP(x):", "1"], fail);
> end);
Error, QDR_ProcessFieldHeader: polynomial 1 must have degree 3 over GF(2)

false
gap> CheckErr(function()
>   QDR_ProcessFieldHeader(["%", "Field:", "GF(8)", "PrimitiveP(x):", "0"], fail);
> end);
Error, QDR_ProcessFieldHeader: polynomial 0 must have degree 3 over GF(2)

false
gap> CheckErr(function()
>   QDR_ProcessFieldHeader(["%", "Field:", "GF(25)", "PrimitiveP(x):", "2*x^2-2*x+4"], fail);
> end);
Error, QDR_ProcessFieldHeader: polynomial 2*x^2-2*x+4 must be monic over GF(5)

false
gap> CheckErr(function()
>   QDR_ProcessFieldHeader(["%", "Field:", "GF(8)", "Poly(x):", "x^3+1"], fail);
> end);
Error, QDR_ProcessFieldHeader: polynomial x^3+1 must be irreducible over GF(2)

false
gap> CheckErr(function()
>   QDR_ProcessFieldHeader(["%", "Field:", "GF(8)", "PrimitiveP(x):", "x^2+x+1"], fail);
> end);
Error, QDR_ProcessFieldHeader: polynomial x^2+x+1 must have degree 
3 over GF(2)

false
gap> CheckErr(function()
>   QDR_ProcessFieldHeader(["%", "Field:", "GF(16)", "PrimitiveP(x):", "x^4+x^3+x^2+x+1"], fail);
> end);
Error, QDR_ProcessFieldHeader: polynomial x^4+x^3+x^2+x+1 must be primitive ov\
er GF(2)

false
gap> CheckErr(function()
>   QDR_ProcessFieldHeader(["%", "Field:", "GF(16)", "IrreducibleP(x):", "x^4+x^3+x^2+x+1",
>     "Format:", "PowerInt"], fail);
> end);
Error, QDR_ProcessFieldHeader: PowerInt format requires 'PrimitiveP(x):' with \
a primitive polynomial, not 'IrreducibleP(x):'

false
gap> CheckErr(function()
>   QDR_ProcessFieldHeader(["%", "Field:", "GF(8)", "Poly(x):", "x^3+x+1",
>     "Format:", "PowerInt"], fail);
> end);
Error, QDR_ProcessFieldHeader: PowerInt format requires 'PrimitiveP(x):' with \
a primitive polynomial, not 'Poly(x):'

false

# Missing value, malformed keyword prefix, duplicate keywords
gap> CheckErr(function() QDR_ProcessFieldHeader(["%", "Field:"], fail); end);
Error, QDR_ProcessFieldHeader: missing value after 'Field:'

false
gap> CheckErr(function() QDR_ProcessFieldHeader(["%", "Format:"], fail); end);
Error, QDR_ProcessFieldHeader: missing value after 'Format:'

false
gap> CheckErr(function()
>   QDR_ProcessFieldHeader(["%", "Field:", "GF(8)", "PrimitiveP(x):"], fail);
> end);
Error, QDR_ProcessFieldHeader: missing polynomial after 'PrimitiveP(x):'

false
gap> CheckErr(function()
>   QDR_ProcessFieldHeader(["%", "Field:", "GF(8)", "PrimitiveP(x):x^3+x+1"], fail);
> end);
Error, QDR_ProcessFieldHeader: invalid polynomial keyword 'PrimitiveP(x):x^3+x\
+1' (must end with ':' followed by space)

false
gap> CheckErr(function()
>   QDR_ProcessFieldHeader(["%", "Poly(x)", "x^3+x+1"], GF(8));
> end);
Error, QDR_ProcessFieldHeader: invalid polynomial keyword 'Poly(x)' (must end \
with ':' followed by space)

false
gap> CheckErr(function()
>   QDR_ProcessFieldHeader(["%", "Field:", "GF(8)", "Field:", "GF(8)"], fail);
> end);
Error, QDR_ProcessFieldHeader: duplicate 'Field:' entry

false
gap> CheckErr(function()
>   QDR_ProcessFieldHeader(["%", "Format:", "VectorInt", "Format:", "VectorInt"], GF(8));
> end);
Error, QDR_ProcessFieldHeader: duplicate 'Format:' entry

false
gap> CheckErr(function()
>   QDR_ProcessFieldHeader(["%", "Field:", "GF(8)", "PrimitiveP(x):", "x^3+x+1",
>     "Poly(x):", "x^3+x+1"], fail);
> end);
Error, QDR_ProcessFieldHeader: duplicate polynomial entry 'Poly(x):' (already \
saw 'PrimitiveP(x):')

false
gap> CheckErr(function()
>   QDR_ProcessFieldHeader(["%", "Field:GF(8)"], fail);
> end);
Error, QDR_ProcessFieldHeader: missing space after colon in 'Field:GF(8)'

false
gap> CheckErr(function()
>   QDR_ProcessFieldHeader(["%", "Format:PowerInt"], GF(8));
> end);
Error, QDR_ProcessFieldHeader: missing space after colon in 'Format:PowerInt'

false
gap> CheckErr(function()
>   QDR_ProcessFieldHeader(["%", "Field:", "GF(5)", "PrimitiveP(x):",
>     "Format:", "PowerInt"], fail);
> end);
Error, QDR_ProcessFieldHeader: missing polynomial after 'PrimitiveP(x):'

false
gap> CheckErr(function()
>   QDR_ProcessFieldHeader(["%", "Field:", "Format:", "PowerInt"], fail);
> end);
Error, QDR_ProcessFieldHeader: missing value after 'Field:'

false

# 4. QDR_ProcEntry: VectorInt, PowerInt, AdditiveInt, legacy 3-element fmt, errors
gap> F25 := GF(25);; a25 := PrimitiveRoot(F25);;
gap> fmtVec25 := [F25, 1, 2, a25];;
gap> fmtPow25 := [F25, 1, 1, a25];;
gap> [QDR_ProcEntry("0", fmtVec25, "t", 1) = Zero(F25),
>     QDR_ProcEntry("4", fmtVec25, "t", 2) = 4 * One(F25),
>     QDR_ProcEntry("-1", fmtVec25, "t", 3) = 4 * One(F25),
>     QDR_ProcEntry("-6", fmtVec25, "t", 4) = 4 * One(F25),
>     QDR_ProcEntry("5", fmtVec25, "t", 5) = a25,
>     QDR_ProcEntry("13", fmtVec25, "t", 6) = 2 * a25 + 3 * One(F25),
>     QDR_ProcEntry("24", fmtVec25, "t", 7) = 4 * a25 + 4 * One(F25)];
[ true, true, true, true, true, true, true ]
gap> CheckErr(function() QDR_ProcEntry("25", fmtVec25, "t.mtx", 9); end);
Error, t.mtx:9: VectorInt value 25 out of range for GF(5^2)
false
gap> [QDR_ProcEntry("-1", fmtPow25, "t", 1) = Zero(F25),
>     QDR_ProcEntry("0", fmtPow25, "t", 2) = One(F25),
>     QDR_ProcEntry("7", fmtPow25, "t", 3) = a25 ^ 7];
[ true, true, true ]
gap> CheckErr(function() QDR_ProcEntry("-2", fmtPow25, "t.mtx", 10); end);
Error, t.mtx:10: Invalid PowerInt exponent -2 (expected >= -1)
false

# Legacy 3-element fmt list compatibility
gap> [QDR_ProcEntry("4", [GF(8), 1, 1], "t", 1) = PrimitiveRoot(GF(8)) ^ 4,
>     QDR_ProcEntry("6", [GF(8), 1, 2], "t", 2) = PrimitiveRoot(GF(8)) ^ 4,
>     QDR_ProcEntry("-1", [GF(5), 1, 0], "t", 3) = 4 * One(GF(5))];
[ true, true, true ]

# 5. Legacy "Powers of GF(" warning safeguard
gap> fnLegacy := WriteRaw("legacy_pow.mtx", Concatenation(
>   "%%MatrixMarket matrix coordinate integer general\n",
>   "% Field: GF(2^3) PrimitiveP(x): x^3+x+1\n",
>   "% Powers of GF(8) primitive element and -1 for Zero are given\n",
>   "1 2 2\n",
>   "1 1 0\n",
>   "1 2 4\n"));;
gap> cw := CaptureWarns(function() return ReadMTXE(fnLegacy); end);;
gap> [Length(cw[2]) = 1,
>     PositionSublist(cw[2][1], "looks like a legacy PowerInt file") <> fail];
[ true, true ]

# Explicit : format := "PowerInt" suppresses warning and decodes as PowerInt
gap> cwPow := CaptureWarns(function()
>   return ReadMTXE(fnLegacy : format := "PowerInt");
> end);;
gap> [Length(cwPow[2]) = 0,
>     cwPow[1][3] = [[One(GF(8)), PrimitiveRoot(GF(8)) ^ 4]]];
[ true, true ]

# Explicit : format := "VectorInt" also suppresses warning
gap> cwVec := CaptureWarns(function()
>   return ReadMTXE(fnLegacy : format := "VectorInt");
> end);;
gap> [Length(cwVec[2]) = 0,
>     cwVec[1][3] = [[Zero(GF(8)), PrimitiveRoot(GF(8)) ^ 2]]];
[ true, true ]

# 6. Round-trips across extension fields, formats, pair in {0, 1, 3}, and tower/non-Conway
gap> MakeTestMat := function(F)
>   local a;
>   a := PrimitiveRoot(F);
>   return [[One(F), a, Zero(F), a ^ 2 + One(F)],
>           [Zero(F), a ^ 3, -One(F), Zero(F)]];
> end;;
gap> testFields := [GF(4), GF(8), GF(9), GF(25), GF(32), GF(49),
>                   GF(65537^2), GF(7^20), GF(GF(4), 2), Fnc];;
gap> allRtOk := true;;
gap> for idx in [1 .. Length(testFields)] do
>   F := testFields[idx];
>   M := MakeTestMat(F);
>   for pval in [0, 1, 3] do
>     fnV := Filename(tmpdir, Concatenation("rt_v_", String(idx), "_", String(pval), ".mtx"));
>     WriteMTXE(fnV, pval, M : field := F);
>     rV := ReadMTXE(fnV);
>     if rV[1] <> F or rV[3] <> M then
>       allRtOk := false;
>     fi;
>     fnP := Filename(tmpdir, Concatenation("rt_p_", String(idx), "_", String(pval), ".mtx"));
>     WriteMTXE(fnP, pval, M : field := F, format := "PowerInt");
>     rP := ReadMTXE(fnP);
>     if rP[1] <> F or rP[3] <> M then
>       allRtOk := false;
>     fi;
>   od;
> od;;
gap> allRtOk;
true

# Extension field with omitted : field still emits % Field: header and round-trips
gap> M8 := MakeTestMat(GF(8));;
gap> fnAuto8 := Filename(tmpdir, "auto_gf8.mtx");;
gap> WriteMTXE(fnAuto8, 0, M8);
gap> rAuto8 := ReadMTXE(fnAuto8);;
gap> [rAuto8[1] = GF(8), rAuto8[3] = M8];
[ true, true ]

# Auto-AdditiveInt when all extension-field entries lie in PrimeField(F) (no PrimitiveP(x):)
gap> Msub := One(GF(25)) * [[1, 0, 4, 2], [0, 3, 0, 1]];;
gap> fnSub := Filename(tmpdir, "sub_gf25.mtx");;
gap> WriteMTXE(fnSub, 0, Msub : field := GF(25));
gap> txtSub := ReadRaw(fnSub);;
gap> [PositionSublist(txtSub, "Format: AdditiveInt") <> fail,
>     PositionSublist(txtSub, "PrimitiveP(x):") = fail,
>     ReadMTXE(fnSub)[1] = GF(25),
>     ReadMTXE(fnSub)[3] = Msub];
[ true, true, true, true ]

# Forcing AdditiveInt when matrix has non-subfield entries raises an error
gap> fnSubErr := Filename(tmpdir, "sub_gf25_err.mtx");;
gap> CheckErr(function()
>   WriteMTXE(fnSubErr, 0, MakeTestMat(GF(25)) : field := GF(25), format := "AdditiveInt");
> end);
Error, WriteMTXE: format 'AdditiveInt' requires all entries in GF(5)
false
gap> IsExistingFile(fnSubErr);
false

# Prime field with explicit : format := "PowerInt" (with and without : field, plus int matrix)
gap> G5 := One(GF(5)) * [[1, 2, 0, 4], [0, 3, 1, 0]];;
gap> fnP5a := Filename(tmpdir, "prime5_pow_a.mtx");;
gap> WriteMTXE(fnP5a, 3, G5 : field := GF(5), format := "PowerInt");
gap> rP5a := ReadMTXE(fnP5a);;
gap> [rP5a[1] = GF(5), rP5a[3] = G5];
[ true, true ]
gap> fnP5b := Filename(tmpdir, "prime5_pow_b.mtx");;
gap> WriteMTXE(fnP5b, 0, G5 : format := "PowerInt");
gap> rP5b := ReadMTXE(fnP5b : field := GF(5));;
gap> rP5b[3] = G5;
true
gap> fnIntPow := Filename(tmpdir, "prime2_int_pow.mtx");;
gap> WriteMTXE(fnIntPow, 0, [[1, 0], [0, 1]] : field := GF(2), format := "PowerInt");
gap> ReadMTXE(fnIntPow)[3] = One(GF(2)) * [[1, 0], [0, 1]];
true
gap> fnP5Vec := Filename(tmpdir, "prime5_vec.mtx");;
gap> WriteMTXE(fnP5Vec, 0, G5 : field := GF(5), format := "VectorInt");
gap> txtP5Vec := ReadRaw(fnP5Vec);;
gap> [PositionSublist(txtP5Vec, "% Values Z(5) are given") <> fail,
>     PositionSublist(txtP5Vec, "GF(5^1)") = fail,
>     ReadMTXE(fnP5Vec)[3] = G5];
[ true, true, true ]

# 7. MatrixMarket variants (array, symmetric, skew-symmetric, hermitian) over extension fields
gap> a8 := PrimitiveRoot(GF(8));;
gap> fnArr8 := WriteRaw("arr_gf8_vec.mtx", Concatenation(
>   "%%MatrixMarket matrix array integer general\n",
>   "% Field: GF(2^3) PrimitiveP(x): x^3+x+1 Format: VectorInt\n",
>   "2 2\n",
>   "1\n", "2\n",
>   "6\n", "0\n"));;
gap> ReadMTXE(fnArr8)[3] = [[One(GF(8)), a8 ^ 4], [a8, Zero(GF(8))]];
true
gap> fnSym9 := WriteRaw("sym_gf9_vec.mtx", Concatenation(
>   "%%MatrixMarket matrix coordinate integer symmetric\n",
>   "% Field: GF(3^2) PrimitiveP(x): x^2-x-1 Format: VectorInt\n",
>   "2 2 2\n",
>   "1 1 1\n",
>   "2 1 5\n"));;
gap> a9 := PrimitiveRoot(GF(9));;
gap> ReadMTXE(fnSym9)[3] = [[One(GF(9)), a9 + 2 * One(GF(9))],
>                           [a9 + 2 * One(GF(9)), Zero(GF(9))]];
true
gap> fnSkew9 := WriteRaw("skew_gf9_pow.mtx", Concatenation(
>   "%%MatrixMarket matrix coordinate integer skew-symmetric\n",
>   "% Field: GF(3^2) PrimitiveP(x): x^2-x-1 Format: PowerInt\n",
>   "2 2 1\n",
>   "2 1 1\n"));;
gap> ReadMTXE(fnSkew9)[3] = [[Zero(GF(9)), -a9], [a9, Zero(GF(9))]];
true
gap> fnHerm9 := WriteRaw("herm_gf9_vec.mtx", Concatenation(
>   "%%MatrixMarket matrix coordinate complex hermitian\n",
>   "% Field: GF(3^2) PrimitiveP(x): x^2-x-1 Format: VectorInt\n",
>   "2 2 2\n",
>   "1 1 3 0\n",
>   "2 1 4 5\n"));;
gap> ReadMTXE(fnHerm9)[3] = [[a9, Zero(GF(9)), a9 + One(GF(9)), -(a9 + 2 * One(GF(9)))],
>                            [a9 + One(GF(9)), a9 + 2 * One(GF(9)), Zero(GF(9)), Zero(GF(9))]];
true

# 8. Non-Conway algebraic tests (GF(2^5) and GF(7^2)) in PowerInt and VectorInt
# 8a. GF(2^5) with non-Conway primitive poly x^5+x^4+x^3+x^2+1 (y^5 = y^4+y^3+y^2+1 -> 29)
gap> hdr32 := QDR_ProcessFieldHeader(
>   ["%", "Field:", "GF(2^5)", "PrimitiveP(x):", "x^5+x^4+x^3+x^2+1"], fail);;
gap> b32 := hdr32[4];;
gap> Value(QDR_ParsePolyStr(GF(2), "x^5+x^4+x^3+x^2+1"), b32) = Zero(GF(32));
true
gap> fnHX32P := WriteRaw("nc32_hx_pow.mtx", Concatenation(
>   "%%MatrixMarket matrix coordinate integer general\n",
>   "% Field: GF(2^5) PrimitiveP(x): x^5+x^4+x^3+x^2+1 Format: PowerInt\n",
>   "1 5 5\n",
>   "1 1 5\n", "1 2 4\n", "1 3 3\n", "1 4 2\n", "1 5 0\n"));;
gap> fnHX32V := WriteRaw("nc32_hx_vec.mtx", Concatenation(
>   "%%MatrixMarket matrix coordinate integer general\n",
>   "% Field: GF(2^5) PrimitiveP(x): x^5+x^4+x^3+x^2+1 Format: VectorInt\n",
>   "1 5 5\n",
>   "1 1 29\n", "1 2 16\n", "1 3 8\n", "1 4 4\n", "1 5 1\n"));;
gap> fnHZ32P := WriteRaw("nc32_hz_pow.mtx", Concatenation(
>   "%%MatrixMarket matrix coordinate integer general\n",
>   "% Field: GF(2^5) PrimitiveP(x): x^5+x^4+x^3+x^2+1 Format: PowerInt\n",
>   "1 5 5\n",
>   "1 1 0\n", "1 2 0\n", "1 3 0\n", "1 4 0\n", "1 5 0\n"));;
gap> fnHZ32V := WriteRaw("nc32_hz_vec.mtx", Concatenation(
>   "%%MatrixMarket matrix coordinate integer general\n",
>   "% Field: GF(2^5) PrimitiveP(x): x^5+x^4+x^3+x^2+1 Format: VectorInt\n",
>   "1 5 5\n",
>   "1 1 1\n", "1 2 1\n", "1 3 1\n", "1 4 1\n", "1 5 1\n"));;
gap> HX32P := ReadMTXE(fnHX32P)[3];; HX32V := ReadMTXE(fnHX32V)[3];;
gap> HZ32P := ReadMTXE(fnHZ32P)[3];; HZ32V := ReadMTXE(fnHZ32V)[3];;
gap> expHX32 := [[b32^5, b32^4, b32^3, b32^2, One(GF(32))]];;
gap> [HX32P = expHX32, HX32V = expHX32,
>     QDR_WeightMat(HX32P * TransposedMat(HZ32P)) = 0,
>     QDR_WeightMat(HX32V * TransposedMat(HZ32V)) = 0];
[ true, true, true, true ]
gap> [DistRandCSS(HX32P, HZ32P, 100, 0, 2 : field := GF(32)),
>     DistRandCSS(HX32V, HZ32V, 100, 0, 2 : field := GF(32))];
[ 2, 2 ]

# 8b. GF(7^2) with non-Conway primitive poly x^2+4*x+5 (y^2=3y+2->23, y^3=4y+6->34; 5=y^8, 4=y^16)
gap> hdr49 := QDR_ProcessFieldHeader(
>   ["%", "Field:", "GF(7^2)", "PrimitiveP(x):", "x^2+4*x+5"], fail);;
gap> b49 := hdr49[4];;
gap> Value(QDR_ParsePolyStr(GF(7), "x^2+4*x+5"), b49) = Zero(GF(49));
true
gap> fnHX49P := WriteRaw("nc49_hx_pow.mtx", Concatenation(
>   "%%MatrixMarket matrix coordinate integer general\n",
>   "% Field: GF(7^2) PrimitiveP(x): x^2+4*x+5 Format: PowerInt\n",
>   "1 4 4\n",
>   "1 1 0\n", "1 2 1\n", "1 3 2\n", "1 4 3\n"));;
gap> fnHX49V := WriteRaw("nc49_hx_vec.mtx", Concatenation(
>   "%%MatrixMarket matrix coordinate integer general\n",
>   "% Field: GF(7^2) PrimitiveP(x): x^2+4*x+5 Format: VectorInt\n",
>   "1 4 4\n",
>   "1 1 1\n", "1 2 7\n", "1 3 23\n", "1 4 34\n"));;
gap> fnHZ49P := WriteRaw("nc49_hz_pow.mtx", Concatenation(
>   "%%MatrixMarket matrix coordinate integer general\n",
>   "% Field: GF(7^2) PrimitiveP(x): x^2+4*x+5 Format: PowerInt\n",
>   "2 4 6\n",
>   "1 1 8\n", "1 2 16\n", "1 3 0\n",
>   "2 2 8\n", "2 3 16\n", "2 4 0\n"));;
gap> fnHZ49V := WriteRaw("nc49_hz_vec.mtx", Concatenation(
>   "%%MatrixMarket matrix coordinate integer general\n",
>   "% Field: GF(7^2) PrimitiveP(x): x^2+4*x+5 Format: VectorInt\n",
>   "2 4 6\n",
>   "1 1 5\n", "1 2 4\n", "1 3 1\n",
>   "2 2 5\n", "2 3 4\n", "2 4 1\n"));;
gap> HX49P := ReadMTXE(fnHX49P)[3];; HX49V := ReadMTXE(fnHX49V)[3];;
gap> HZ49P := ReadMTXE(fnHZ49P)[3];; HZ49V := ReadMTXE(fnHZ49V)[3];;
gap> expHX49 := [[One(GF(49)), b49, b49^2, b49^3]];;
gap> [HX49P = expHX49, HX49V = expHX49, HZ49P = HZ49V,
>     QDR_WeightMat(HX49P * TransposedMat(HZ49P)) = 0];
[ true, true, true, true ]
gap> [DistRandCSS(HX49P, HZ49P, 100, 0, 2 : field := GF(49)),
>     DistRandCSS(HX49V, HZ49V, 100, 0, 2 : field := GF(49)),
>     DistRandCSS(HZ49P, HX49P, 100, 0, 2 : field := GF(49)),
>     DistRandCSS(HZ49V, HX49V, 100, 0, 2 : field := GF(49))];
[ 2, 2, 3, 3 ]

# 8c. GF(2^4) with non-primitive irreducible x^4+x^3+x^2+x+1 (IrreducibleP(x): and Poly(x):)
gap> b16 := QDR_ProcessFieldHeader(
>   ["%", "Field:", "GF(2^4)", "IrreducibleP(x):", "x^4+x^3+x^2+x+1"], fail)[4];;
gap> fnHX16I := WriteRaw("irred16_hx.mtx", Concatenation(
>   "%%MatrixMarket matrix coordinate integer general\n",
>   "% Field: GF(2^4) IrreducibleP(x): x^4+x^3+x^2+x+1 Format: VectorInt\n",
>   "1 5 5\n",
>   "1 1 1\n", "1 2 2\n", "1 3 4\n", "1 4 8\n", "1 5 15\n"));;
gap> fnHZ16P := WriteRaw("irred16_hz.mtx", Concatenation(
>   "%%MatrixMarket matrix coordinate integer general\n",
>   "% Field: GF(2^4) Poly(x): x^4+x^3+x^2+x+1\n",
>   "2 5 10\n",
>   "1 1 1\n", "1 2 1\n", "1 3 1\n", "1 4 1\n", "1 5 1\n",
>   "2 1 1\n", "2 2 2\n", "2 3 4\n", "2 4 8\n", "2 5 15\n"));;
gap> HX16 := ReadMTXE(fnHX16I)[3];; HZ16 := ReadMTXE(fnHZ16P)[3];;
gap> [HX16 = [[One(GF(16)), b16, b16^2, b16^3, b16^4]],
>     QDR_WeightMat(HX16 * TransposedMat(HZ16)) = 0,
>     DistRandCSS(HX16, HZ16, 100, 0, 2 : field := GF(16)),
>     DistRandCSS(HZ16, HX16, 100, 0, 2 : field := GF(16))];
[ true, true, 2, 3 ]

# 8d. Large non-Conway field GF(2^21) (Size > 2^20): convDeg = fail, VectorInt & PowerInt
gap> poly21Str := "x^21+x^18+x^14+x^13+x^11+x^10+x^9+x^8+x^6+x^5+x^4+x+1";;
gap> hdr21V := QDR_ProcessFieldHeader(
>   ["%", "Field:", "GF(2^21)", "PrimitiveP(x):", poly21Str, "Format:", "VectorInt"], fail);;
gap> hdr21P := QDR_ProcessFieldHeader(
>   ["%", "Field:", "GF(2^21)", "PrimitiveP(x):", poly21Str, "Format:", "PowerInt"], fail);;
gap> b21 := hdr21V[4];;
gap> [hdr21V[1] = GF(2^21), hdr21V[2] = fail, hdr21P[2] = fail, hdr21P[4] = b21,
>     Value(QDR_ParsePolyStr(GF(2), poly21Str), b21) = Zero(GF(2^21))];
[ true, true, true, true, true ]
gap> [QDR_ProcEntry("5", hdr21V, "t", 1) = b21^2 + One(GF(2^21)),
>     QDR_ProcEntry("3", hdr21P, "t", 2) = b21^3,
>     QDR_ProcEntry("-1", hdr21P, "t", 3) = Zero(GF(2^21))];
[ true, true, true ]

# 9. SampleFileC (PowerInt) and SampleFileD (VectorInt) + GF(8) cyclic round-trip
gap> fnSampleC := WriteRaw("sample_c.mtx", Concatenation(
>   "%%MatrixMarket matrix coordinate complex general\n",
>   "% Field: GF(2^3) PrimitiveP(x): x^3+x+1 Format: PowerInt\n",
>   "% code [[5,1,3]]_8\n",
>   "% cyclic w=4 x^6+Z(2^3)^4*x^5+Z(2^3)^4*x^3+Z(2)^0\n",
>   "% Powers of GF(8) primitive element and -1 for Zero are given\n",
>   "5 5 20\n",
>   "1 1 0 -1\n", "1 2 -1 4\n", "1 3 -1 4\n", "1 4 0 -1\n",
>   "2 2 0 -1\n", "2 3 -1 4\n", "2 4 -1 4\n", "2 5 0 -1\n",
>   "3 1 0 -1\n", "3 3 0 -1\n", "3 4 -1 4\n", "3 5 -1 4\n",
>   "4 1 -1 4\n", "4 2 0 -1\n", "4 4 0 -1\n", "4 5 -1 4\n",
>   "5 1 -1 4\n", "5 2 -1 4\n", "5 3 0 -1\n", "5 5 0 -1\n"));;
gap> fnSampleD := WriteRaw("sample_d.mtx", Concatenation(
>   "%%MatrixMarket matrix coordinate complex general\n",
>   "% Field: GF(2^3) PrimitiveP(x): x^3+x+1 Format: VectorInt\n",
>   "% code [[5,1,3]]_8\n",
>   "% cyclic w=4 x^6+Z(2^3)^4*x^5+Z(2^3)^4*x^3+Z(2)^0\n",
>   "% Base-2 polynomial integers for GF(2^3) are given\n",
>   "5 5 20\n",
>   "1 1 1 0\n", "1 2 0 6\n", "1 3 0 6\n", "1 4 1 0\n",
>   "2 2 1 0\n", "2 3 0 6\n", "2 4 0 6\n", "2 5 1 0\n",
>   "3 1 1 0\n", "3 3 1 0\n", "3 4 0 6\n", "3 5 0 6\n",
>   "4 1 0 6\n", "4 2 1 0\n", "4 4 1 0\n", "4 5 0 6\n",
>   "5 1 0 6\n", "5 2 0 6\n", "5 3 1 0\n", "5 5 1 0\n"));;
gap> cwC := CaptureWarns(function() return ReadMTXE(fnSampleC); end);;
gap> cwD := CaptureWarns(function() return ReadMTXE(fnSampleD); end);;
gap> [Length(cwC[2]) = 0, Length(cwD[2]) = 0, cwC[1][3] = cwD[1][3]];
[ true, true, true ]
gap> [DistRandStab(cwC[1][3], 100, 0, 2 : field := cwC[1][1]),
>     DistRandStab(cwD[1][3], 100, 0, 2 : field := cwD[1][1])];
[ 3, 3 ]
gap> fnCycRt := Filename(tmpdir, "sample_d_rt.mtx");;
gap> WriteMTXE(fnCycRt, 3, cwC[1][3], cwC[1][4]{[1, 2]} : field := cwC[1][1]);
gap> ReadRaw(fnCycRt) = ReadRaw(fnSampleD);
true
gap> STOP_TEST("extension_fields.tst", 1);
