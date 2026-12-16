# Unit tests for MTX/MTXE variants, whitespace handling, and I/O edge cases
gap> START_TEST("mtx_variants.tst");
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

# 1. Comment-free and % Field:-only MTX files (4x4 and 2x3)
gap> fn := WriteRaw("nocomment_4x4.mtx", Concatenation(
>   "%%MatrixMarket matrix coordinate integer general\n",
>   "4 4 2\n",
>   "2 2 1\n",
>   "1 1 1\n"));;
gap> res := ReadMTXE(fn);;
gap> [res[1], res[2], DimensionsMat(res[3]), res[4]];
[ GF(2), 0, [ 4, 4 ], [  ] ]
gap> res[3] = One(GF(2)) * [[1,0,0,0],[0,1,0,0],[0,0,0,0],[0,0,0,0]];
true
gap> fn := WriteRaw("fieldonly_2x3.mtx", Concatenation(
>   "%%MatrixMarket matrix coordinate integer general\n",
>   "% Field: GF(3)\n",
>   "2 3 2\n",
>   "1 1 1\n",
>   "2 3 2\n"));;
gap> res := ReadMTXE(fn);;
gap> [res[1], res[2], DimensionsMat(res[3]), res[4]];
[ GF(3), 0, [ 2, 3 ], [  ] ]
gap> res[3] = One(GF(3)) * [[1,0,0],[0,0,2]];
true

# 2. % Field: Z(5) and Z(17) headers + QDR_ParseFieldStr validation
gap> fn := WriteRaw("field_z5.mtx", Concatenation(
>   "%%MatrixMarket matrix coordinate integer general\n",
>   "% Field: Z(5)\n",
>   "2 2 2\n",
>   "1 1 2\n",
>   "2 2 -1\n"));;
gap> res := ReadMTXE(fn);;
gap> [res[1], res[3] = One(GF(5)) * [[2,0],[0,4]]];
[ GF(5), true ]
gap> [QDR_ParseFieldStr("Z(5)"), QDR_ParseFieldStr("Z(17)")];
[ GF(5), GF(17) ]
gap> CheckErr(function() QDR_ParseFieldStr("Z(-5)"); end);

 Argument of Z(-5) should be a positive prime
Error, 
 QDR_ParseFieldStr: Invalid argument format str=Z(-5)
 valid format: 'GF(p)', 'Z(p)', 'GF(p^m)', 'GF(q)'
 with 'p' positive prime, 'm' positive integer, and 'q' a prime power

false
gap> CheckErr(function() QDR_ParseFieldStr("Z(4)"); end);

 Argument of Z(4) should be a positive prime
Error, 
 QDR_ParseFieldStr: Invalid argument format str=Z(4)
 valid format: 'GF(p)', 'Z(p)', 'GF(p^m)', 'GF(q)'
 with 'p' positive prime, 'm' positive integer, and 'q' a prime power

false
gap> CheckErr(function() QDR_ParseFieldStr("GF(-2^2)"); end);

 Argument of GF(-2^2) should be a prime power
Error, 
 QDR_ParseFieldStr: Invalid argument format str=GF(-2^2)
 valid format: 'GF(p)', 'Z(p)', 'GF(p^m)', 'GF(q)'
 with 'p' positive prime, 'm' positive integer, and 'q' a prime power

false
gap> CheckErr(function() QDR_ParseFieldStr("GF(2^0)"); end);

 Argument of GF(2^0) should be a prime power
Error, 
 QDR_ParseFieldStr: Invalid argument format str=GF(2^0)
 valid format: 'GF(p)', 'Z(p)', 'GF(p^m)', 'GF(q)'
 with 'p' positive prime, 'm' positive integer, and 'q' a prime power

false
gap> CheckErr(function() QDR_ParseFieldStr("GF(-5)"); end);

 Argument of GF(-5) should be a prime power
Error, 
 QDR_ParseFieldStr: Invalid argument format str=GF(-5)
 valid format: 'GF(p)', 'Z(p)', 'GF(p^m)', 'GF(q)'
 with 'p' positive prime, 'm' positive integer, and 'q' a prime power

false
gap> CheckErr(function() QDR_ParseFieldStr("GF(2^3^)"); end);

 Argument of GF(2^3^) should be a prime power
Error, 
 QDR_ParseFieldStr: Invalid argument format str=GF(2^3^)
 valid format: 'GF(p)', 'Z(p)', 'GF(p^m)', 'GF(q)'
 with 'p' positive prime, 'm' positive integer, and 'q' a prime power

false

# 3. QDR_FieldHeaderStr: prime field, long GF(7^20) header, infinite field rejection
gap> QDR_FieldHeaderStr(GF(7));
"% Field: GF(7)"
gap> hdr720 := QDR_FieldHeaderStr(GF(7^20));;
gap> PositionSublist(hdr720, "\\\n") = fail and Length(hdr720) > 80;
true
gap> CheckErr(function() QDR_FieldHeaderStr(Rationals); end);
Error, QDR_FieldHeaderStr: argument must be a finite field, got Rationals
false

# 4. QDR_ProcEntry error message formatting and empty-string rejection
gap> CheckErr(function() QDR_ProcEntry("abc", [GF(3), 1, 0], "sample.mtx", 7); end);
Error, sample.mtx:7: Invalid entry 'abc', expected an integer
false
gap> CheckErr(function() QDR_ProcEntry("", [GF(3), 1, 0], "sample.mtx", 8); end);
Error, sample.mtx:8: Invalid entry '', expected an integer
false

# 5. WriteMTXE: >80-char comments, single list-of-strings, empty comment, .mtx suffix
gap> G3 := One(GF(3)) * [[1, 0, 2, 1], [0, 2, 1, 0]];;
gap> longC := Concatenation("% ", ListWithIdenticalEntries(100, 'a'));;
gap> fnBase := Filename(tmpdir, "write_test_auto");;
gap> WriteMTXE(fnBase, 3, G3, [longC, "", "plain comment"] : field := GF(3));
gap> res := ReadMTXE(Concatenation(fnBase, ".mtx"));;
gap> [res[1], res[2], res[3] = G3];
[ GF(3), 1, true ]
gap> Length(res[4]) = 4 and res[4][1] = longC and res[4][3] = "% plain comment";
true

# Round-trip lis[4] list of comments back into WriteMTXE
gap> fnRt := Filename(tmpdir, "roundtrip_comments.mtx");;
gap> WriteMTXE(fnRt, 3, res[3], res[4] : field := res[1]);
gap> res2 := ReadMTXE(fnRt);;
gap> [res2[1], res2[3] = G3, res2[4][1] = longC];
[ GF(3), true, true ]

# WriteMTXE empty comment list [], empty string "", and comment-free round-trip
gap> fnEmptyList := Filename(tmpdir, "empty_comment_list.mtx");;
gap> WriteMTXE(fnEmptyList, 0, G3, [] : field := GF(3));
gap> ReadMTXE(fnEmptyList)[4];
[ "% Values Z(3) are given" ]
gap> fnEmptyStr := Filename(tmpdir, "empty_comment_str.mtx");;
gap> WriteMTXE(fnEmptyStr, 0, G3, "" : field := GF(3));
gap> ReadMTXE(fnEmptyStr)[4];
[ "% ", "% Values Z(3) are given" ]
gap> fnCf := WriteRaw("cf_rt_in.mtx", Concatenation(
>   "%%MatrixMarket matrix coordinate integer general\n",
>   "2 2 1\n",
>   "1 1 1\n"));;
gap> lisCf := ReadMTXE(fnCf);;
gap> fnCfOut := Filename(tmpdir, "cf_rt_out.mtx");;
gap> WriteMTXE(fnCfOut, 0, lisCf[3], lisCf[4]);
gap> ReadMTXE(fnCfOut)[4];
[ "% Values Z(2) are given" ]

# WriteMTXE with omitted : field infers GF(3) and omits % Field: header line
gap> fnNoOpt := Filename(tmpdir, "no_field_opt.mtx");;
gap> WriteMTXE(fnNoOpt, 0, G3, "inferred");
gap> ReadMTXE(fnNoOpt)[1];
GF(2)
gap> resNoOpt := ReadMTXE(fnNoOpt : field := GF(3));;
gap> resNoOpt[3] = G3;
true

# WriteMTXE validation errors
gap> CheckErr(function() WriteMTXE(fnRt, 2, G3 : field := GF(3)); end);
Error, WriteMTXE: parameter pair=2 not supported, must be in {0, 1, 3}
false
gap> CheckErr(function() WriteMTXE(fnRt, 1/2, G3 : field := GF(3)); end);
Error, WriteMTXE: parameter pair=1/2 not supported, must be in {0, 1, 3}
false
gap> CheckErr(function() WriteMTXE(fnRt, 3, One(GF(3))*[[1,2,0]] : field := GF(3)); end);
Error, WriteMTXE: pair=3 requires an even number of columns, got 3
false
gap> CheckErr(function() WriteMTXE(fnRt, 1, One(GF(3))*[[1,2,0]] : field := GF(3)); end);
Error, WriteMTXE: pair=1 requires an even number of columns, got 3
false
gap> CheckErr(function() WriteMTXE(fnRt, 0, [] : field := GF(2)); end);
Error, WriteMTXE: G must be a non-empty matrix
false
gap> CheckErr(function() WriteMTXE(fnRt, 0, [[]] : field := GF(2)); end);
Error, WriteMTXE: G must be a non-empty matrix
false
gap> CheckErr(function() WriteMTXE(fnRt, 0, [[1,2], 3] : field := GF(2)); end);
Error, WriteMTXE: G must be a non-empty matrix
false
gap> CheckErr(function() WriteMTXE(fnRt, 0, ["ab", "cd"] : field := GF(2)); end);
Error, WriteMTXE: G must be a non-empty matrix
false
gap> CheckErr(function() WriteMTXE(fnRt, 0, G3, ["ok", []] : field := GF(3)); end);
Error, WriteMTXE: comment entry 2 must be a string
false
gap> CheckErr(function() WriteMTXE(fnRt, 0, [[1,0],[0,1]] : field := GF(4)); end);
Error, WriteMTXE: extension field requires finite-field matrix entries
false
gap> CheckErr(function() WriteMTXE(fnRt, 0, G3 : field := GF(2)); end);
Error, WriteMTXE: matrix entries are not in field GF(2)
false

# 6. Whitespace variations: tabs, multiple spaces, leading spaces, CRLF, blank lines, nnz=0
gap> fn := WriteRaw("whitespace_crlf.mtx", Concatenation(
>   "%%MatrixMarket\tmatrix   coordinate  integer   general\r\n",
>   "  %  Field:   GF(5)\r\n",
>   "  % comment with leading spaces\r\n",
>   "\r\n",
>   "  2\t3   2 \r\n",
>   "1\t2   3\r\n",
>   "\r\n",
>   "  2   3\t-1\r\n",
>   "\r\n\r\n"));;
gap> res := ReadMTXE(fn);;
gap> [res[1], res[3] = One(GF(5)) * [[0,3,0],[0,0,4]]];
[ GF(5), true ]
gap> fn := WriteRaw("nnz_zero.mtx", Concatenation(
>   "%%MatrixMarket matrix coordinate integer general\n",
>   "% all-zero matrix\n",
>   "2 3 0\n"));;
gap> res := ReadMTXE(fn);;
gap> res[3] = NullMat(2, 3, GF(2));
true
gap> fn := WriteRaw("empty_0x0.mtx", Concatenation(
>   "%%MatrixMarket matrix coordinate integer general\n",
>   "0 0 0\n"));;
gap> ReadMTXE(fn)[3];
[  ]

# 7. All compatible NIST MatrixMarket variants + case-insensitive banner + pair=0,1,2,3
# 7a. coordinate integer general with pair=0, 1, 2
gap> fn := WriteRaw("coord_int_gen.mtx", Concatenation(
>   "%%MatrixMarket MATRIX Coordinate INTEGER General\n",
>   "% Field: GF(5)\n",
>   "2 4 4\n",
>   "1 1 1\n",
>   "1 3 2\n",
>   "2 2 3\n",
>   "2 4 4\n"));;
gap> r0 := ReadMTXE(fn, 0);; r1 := ReadMTXE(fn, 1);; r2 := ReadMTXE(fn, 2);;
gap> [r0[2], r1[2], r2[2]];
[ 0, 1, 1 ]
gap> r0[3] = One(GF(5)) * [[1,0,2,0],[0,3,0,4]];
true
gap> r2[3] = One(GF(5)) * [[1,2,0,0],[0,0,3,4]];
true

# 7b. coordinate pattern general (pair=0, 2)
gap> fn := WriteRaw("coord_pat_gen.mtx", Concatenation(
>   "%%MatrixMarket matrix coordinate pattern general\n",
>   "% Field: GF(3)\n",
>   "2 4 3\n",
>   "1 1\n",
>   "1 3\n",
>   "2 4\n"));;
gap> rp0 := ReadMTXE(fn);; rp2 := ReadMTXE(fn, 2);;
gap> [rp0[1], rp0[2], rp0[3] = One(GF(3)) * [[1,0,1,0],[0,0,0,1]]];
[ GF(3), 0, true ]
gap> [rp2[2], rp2[3] = One(GF(3)) * [[1,1,0,0],[0,0,0,1]]];
[ 1, true ]

# 7c. coordinate integer symmetric
gap> fn := WriteRaw("coord_int_sym.mtx", Concatenation(
>   "%%MatrixMarket matrix coordinate integer symmetric\n",
>   "% Field: GF(5)\n",
>   "3 3 3\n",
>   "1 1 2\n",
>   "2 1 3\n",
>   "3 2 4\n"));;
gap> ReadMTXE(fn)[3] = One(GF(5)) * [[2,3,0],[3,0,4],[0,4,0]];
true

# 7d. coordinate pattern symmetric
gap> fn := WriteRaw("coord_pat_sym.mtx", Concatenation(
>   "%%MatrixMarket matrix coordinate pattern symmetric\n",
>   "3 3 2\n",
>   "1 1\n",
>   "3 1\n"));;
gap> ReadMTXE(fn)[3] = One(GF(2)) * [[1,0,1],[0,0,0],[1,0,0]];
true

# 7e. coordinate integer skew-symmetric
gap> fn := WriteRaw("coord_int_skew.mtx", Concatenation(
>   "%%MatrixMarket matrix coordinate integer skew-symmetric\n",
>   "% Field: GF(5)\n",
>   "3 3 2\n",
>   "2 1 2\n",
>   "3 2 1\n"));;
gap> ReadMTXE(fn)[3] = One(GF(5)) * [[0,3,0],[2,0,4],[0,1,0]];
true

# 7f. coordinate complex general, symmetric, skew-symmetric, hermitian
gap> fn := WriteRaw("coord_cplx_gen.mtx", Concatenation(
>   "%%MatrixMarket matrix coordinate complex general\n",
>   "% Field: GF(5)\n",
>   "2 2 2\n",
>   "1 2 2 3\n",
>   "2 1 4 1\n"));;
gap> rc := ReadMTXE(fn);;
gap> [rc[2], rc[3] = One(GF(5)) * [[0,0,2,3],[4,1,0,0]]];
[ 1, true ]
gap> fn := WriteRaw("coord_cplx_sym.mtx", Concatenation(
>   "%%MatrixMarket matrix coordinate complex symmetric\n",
>   "% Field: GF(5)\n",
>   "2 2 2\n",
>   "1 1 1 2\n",
>   "2 1 3 4\n"));;
gap> ReadMTXE(fn)[3] = One(GF(5)) * [[1,2,3,4],[3,4,0,0]];
true
gap> fn := WriteRaw("coord_cplx_skew.mtx", Concatenation(
>   "%%MatrixMarket matrix coordinate complex skew-symmetric\n",
>   "% Field: GF(5)\n",
>   "2 2 1\n",
>   "2 1 2 3\n"));;
gap> ReadMTXE(fn)[3] = One(GF(5)) * [[0,0,3,2],[2,3,0,0]];
true
gap> fn := WriteRaw("coord_cplx_herm.mtx", Concatenation(
>   "%%MatrixMarket matrix coordinate complex hermitian\n",
>   "% Field: GF(5)\n",
>   "2 2 2\n",
>   "1 1 2 0\n",
>   "2 1 3 4\n"));;
gap> ReadMTXE(fn)[3] = One(GF(5)) * [[2,0,3,1],[3,4,0,0]];
true

# 7g. array integer general (column-major order), symmetric, skew-symmetric
gap> fn := WriteRaw("arr_int_gen.mtx", Concatenation(
>   "%%MatrixMarket matrix array integer general\n",
>   "% Field: GF(7)\n",
>   "2 3\n",
>   "1\n", "4\n",
>   "2\n", "5\n",
>   "3\n", "6\n"));;
gap> ReadMTXE(fn)[3] = One(GF(7)) * [[1,2,3],[4,5,6]];
true
gap> fn := WriteRaw("arr_int_sym.mtx", Concatenation(
>   "%%MatrixMarket matrix array integer symmetric\n",
>   "% Field: GF(7)\n",
>   "3 3\n",
>   "1\n", "2\n", "3\n",
>   "4\n", "5\n",
>   "6\n"));;
gap> ReadMTXE(fn)[3] = One(GF(7)) * [[1,2,3],[2,4,5],[3,5,6]];
true
gap> fn := WriteRaw("arr_int_skew.mtx", Concatenation(
>   "%%MatrixMarket matrix array integer skew-symmetric\n",
>   "% Field: GF(7)\n",
>   "3 3\n",
>   "2\n", "3\n",
>   "5\n"));;
gap> ReadMTXE(fn)[3] = One(GF(7)) * [[0,5,4],[2,0,2],[3,5,0]];
true

# 7h. array complex general, symmetric, skew-symmetric, hermitian
gap> fn := WriteRaw("arr_cplx_gen.mtx", Concatenation(
>   "%%MatrixMarket matrix array complex general\n",
>   "% Field: GF(5)\n",
>   "2 2\n",
>   "1 2\n", "3 4\n",
>   "0 1\n", "2 0\n"));;
gap> ReadMTXE(fn)[3] = One(GF(5)) * [[1,2,0,1],[3,4,2,0]];
true
gap> fn := WriteRaw("arr_cplx_sym.mtx", Concatenation(
>   "%%MatrixMarket matrix array complex symmetric\n",
>   "% Field: GF(5)\n",
>   "2 2\n",
>   "1 2\n", "3 4\n",
>   "2 1\n"));;
gap> ReadMTXE(fn)[3] = One(GF(5)) * [[1,2,3,4],[3,4,2,1]];
true
gap> fn := WriteRaw("arr_cplx_skew.mtx", Concatenation(
>   "%%MatrixMarket matrix array complex skew-symmetric\n",
>   "% Field: GF(5)\n",
>   "2 2\n",
>   "1 3\n"));;
gap> ReadMTXE(fn)[3] = One(GF(5)) * [[0,0,4,2],[1,3,0,0]];
true
gap> fn := WriteRaw("arr_cplx_herm.mtx", Concatenation(
>   "%%MatrixMarket matrix array complex hermitian\n",
>   "% Field: GF(5)\n",
>   "2 2\n",
>   "1 0\n", "2 3\n",
>   "4 0\n"));;
gap> ReadMTXE(fn)[3] = One(GF(5)) * [[1,0,2,2],[2,3,4,0]];
true

# 8. ReadMTXE strict error checks (real rejection, NIST invalid combos, bounds, counts)
gap> fn := WriteRaw("err_real.mtx", Concatenation(
>   "%%MatrixMarket matrix coordinate real general\n",
>   "2 2 1\n1 1 1\n"));;
gap> CheckErr(function() ReadMTXE(fn); end);
Error, ReadMTXE: unsupported field 'real' (only integer, pattern, complex)
false
gap> fn := WriteRaw("err_arr_pat.mtx", Concatenation(
>   "%%MatrixMarket matrix array pattern general\n",
>   "2 2\n"));;
gap> CheckErr(function() ReadMTXE(fn); end);
Error, ReadMTXE: 'array' format cannot have 'pattern' field
false
gap> fn := WriteRaw("err_pat_skew.mtx", Concatenation(
>   "%%MatrixMarket matrix coordinate pattern skew-symmetric\n",
>   "2 2 1\n2 1\n"));;
gap> CheckErr(function() ReadMTXE(fn); end);
Error, ReadMTXE: 'pattern' field cannot have 'skew-symmetric' symmetry
false
gap> fn := WriteRaw("err_int_herm.mtx", Concatenation(
>   "%%MatrixMarket matrix coordinate integer hermitian\n",
>   "2 2 1\n1 1 1\n"));;
gap> CheckErr(function() ReadMTXE(fn); end);
Error, ReadMTXE: 'hermitian' symmetry requires 'complex' field
false
gap> fn := WriteRaw("err_banner_case.mtx", Concatenation(
>   "%%matrixmarket matrix coordinate integer general\n",
>   "1 1 0\n"));;
gap> CheckErr(function() ReadMTXE(fn); end);
Error, ReadMTXE: invalid MatrixMarket banner
false
gap> CheckErr(function() ReadMTXE("nonexistent_qdistrnd_file_xyz.mtx"); end);
Error, ReadMTXE: cannot open file 'nonexistent_qdistrnd_file_xyz.mtx'
false
gap> fn := WriteRaw("err_empty.mtx", "");;
gap> CheckErr(function() ReadMTXE(fn); end);
Error, ReadMTXE: input file is empty
false
gap> fn := WriteRaw("err_nodim.mtx", Concatenation(
>   "%%MatrixMarket matrix coordinate integer general\n",
>   "% only comments\n"));;
gap> CheckErr(function() ReadMTXE(fn); end);
Error, ReadMTXE: input file is missing matrix dimension line
false
gap> fn := WriteRaw("err_nonsquare.mtx", Concatenation(
>   "%%MatrixMarket matrix coordinate integer symmetric\n",
>   "2 3 0\n"));;
gap> CheckErr(function() ReadMTXE(fn); end);
Error, ReadMTXE: symmetric matrix must be square (got 2x3)
false
gap> fn := WriteRaw("err_upper_tri.mtx", Concatenation(
>   "%%MatrixMarket matrix coordinate integer symmetric\n",
>   "2 2 1\n",
>   "1 2 1\n"));;
gap> CheckErr(function() ReadMTXE(fn); end);
Error, ReadMTXE: line 3: symmetric entry (1,2) must satisfy row >= col
false
gap> fn := WriteRaw("err_skew_diag.mtx", Concatenation(
>   "%%MatrixMarket matrix coordinate integer skew-symmetric\n",
>   "2 2 1\n",
>   "1 1 1\n"));;
gap> CheckErr(function() ReadMTXE(fn); end);
Error, ReadMTXE: line 3: skew-symmetric entry (1,1) must satisfy row > col
false
gap> fn := WriteRaw("err_herm_diag.mtx", Concatenation(
>   "%%MatrixMarket matrix coordinate complex hermitian\n",
>   "% Field: GF(5)\n",
>   "2 2 1\n",
>   "1 1 1 2\n"));;
gap> CheckErr(function() ReadMTXE(fn); end);
Error, ReadMTXE: line 4: hermitian diagonal (1,1) must have zero imag part
false
gap> fn := WriteRaw("err_bad_nnz.mtx", Concatenation(
>   "%%MatrixMarket matrix coordinate integer general\n",
>   "2 2 2\n",
>   "1 1 1\n"));;
gap> CheckErr(function() ReadMTXE(fn); end);
Error, ReadMTXE: declared 2 entries but found 1
false
gap> fn := WriteRaw("err_arr_count.mtx", Concatenation(
>   "%%MatrixMarket matrix array integer general\n",
>   "2 2\n",
>   "1\n", "0\n", "1\n"));;
gap> CheckErr(function() ReadMTXE(fn); end);
Error, ReadMTXE: expected 4 array entries, got 3
false
gap> fn := WriteRaw("err_oob.mtx", Concatenation(
>   "%%MatrixMarket matrix coordinate integer general\n",
>   "2 2 1\n",
>   "3 1 1\n"));;
gap> CheckErr(function() ReadMTXE(fn); end);
Error, ReadMTXE: line 3: index (3,1) out of range for 2x2
false
gap> fn := WriteRaw("err_comment_in_data.mtx", Concatenation(
>   "%%MatrixMarket matrix coordinate integer general\n",
>   "2 2 1\n",
>   "% bad comment\n",
>   "1 1 1\n"));;
gap> CheckErr(function() ReadMTXE(fn); end);
Error, ReadMTXE: line 3: unexpected comment line inside matrix data
false
gap> fn := WriteRaw("err_odd_pair1.mtx", Concatenation(
>   "%%MatrixMarket matrix coordinate integer general\n",
>   "2 3 0\n"));;
gap> CheckErr(function() ReadMTXE(fn, 1); end);
Error, ReadMTXE: pair=1 requires an even number of columns, got 3
false
gap> CheckErr(function() ReadMTXE(fn, 3); end);
Error, ReadMTXE: integer matrix must have 0<=pair<=2, not 3
false
gap> CheckErr(function() ReadMTXE(fn, 1/2); end);
Error, ReadMTXE: pair must be an integer, got 1/2
false
gap> fnCplxErr := WriteRaw("err_cplx_pair0.mtx", Concatenation(
>   "%%MatrixMarket matrix coordinate complex general\n",
>   "2 2 0\n"));;
gap> CheckErr(function() ReadMTXE(fnCplxErr, 0); end);
Error, ReadMTXE: complex matrix must have pair=3, not 0
false

# 9. Duplicate coordinate entries (dist-m4ri-compatible summation + InfoWarning)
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

# 9a. GF(2) XOR cancellation: triple (1,1) -> 1 and double (1,2) -> 0
gap> fnDup2 := WriteRaw("dup_gf2.mtx", Concatenation(
>   "%%MatrixMarket matrix coordinate integer general\n",
>   "2 3 6\n",
>   "1 1 1\n",
>   "1 2 1\n",
>   "1 1 1\n",
>   "1 2 1\n",
>   "1 1 1\n",
>   "2 3 1\n"));;
gap> cw := CaptureWarns(function() return ReadMTXE(fnDup2); end);;
gap> [cw[1][3] = One(GF(2)) * [[1,0,0],[0,0,1]], Length(cw[2]) = 1,
>     PositionSublist(cw[2][1], "2 position(s)") <> fail,
>     PositionSublist(cw[2][1], "(first: row 1, col 1, 1-based)") <> fail,
>     PositionSublist(cw[2][1], "1 position(s) became zero") <> fail];
[ true, true, true, true, true ]

# 9b. GF(5) addition (2+4=1) and cancellation (2+3=0)
gap> fnDup5 := WriteRaw("dup_gf5.mtx", Concatenation(
>   "%%MatrixMarket matrix coordinate integer general\n",
>   "% Field: GF(5)\n",
>   "2 2 5\n",
>   "1 1 2\n",
>   "1 2 2\n",
>   "1 1 4\n",
>   "1 2 3\n",
>   "2 2 4\n"));;
gap> cw := CaptureWarns(function() return ReadMTXE(fnDup5); end);;
gap> [cw[1][3] = One(GF(5)) * [[1,0],[0,4]], Length(cw[2]) = 1,
>     PositionSublist(cw[2][1], "2 position(s)") <> fail,
>     PositionSublist(cw[2][1], "values summed in GF(5)") <> fail,
>     PositionSublist(cw[2][1], "1 position(s) became zero") <> fail];
[ true, true, true, true, true ]

# 9c. pattern duplicates (mod 2 and mod 3)
gap> fnDupPat := WriteRaw("dup_pat.mtx", Concatenation(
>   "%%MatrixMarket matrix coordinate pattern general\n",
>   "2 2 3\n",
>   "1 1\n",
>   "1 1\n",
>   "2 2\n"));;
gap> cw := CaptureWarns(function() return ReadMTXE(fnDupPat); end);;
gap> [cw[1][3] = One(GF(2)) * [[0,0],[0,1]], Length(cw[2]) = 1,
>     PositionSublist(cw[2][1], "1 position(s) became zero") <> fail];
[ true, true, true ]
gap> cw := CaptureWarns(function() return ReadMTXE(fnDupPat : field := GF(3)); end);;
gap> [cw[1][3] = One(GF(3)) * [[2,0],[0,1]], Length(cw[2]) = 1,
>     PositionSublist(cw[2][1], "0 position(s) became zero") <> fail];
[ true, true, true ]

# 9d. symmetric and skew-symmetric off-diagonal duplicates
gap> fnDupSym := WriteRaw("dup_sym.mtx", Concatenation(
>   "%%MatrixMarket matrix coordinate integer symmetric\n",
>   "% Field: GF(5)\n",
>   "2 2 3\n",
>   "1 1 1\n",
>   "2 1 2\n",
>   "2 1 2\n"));;
gap> cw := CaptureWarns(function() return ReadMTXE(fnDupSym); end);;
gap> [cw[1][3] = One(GF(5)) * [[1,4],[4,0]], Length(cw[2]) = 1,
>     PositionSublist(cw[2][1], "1 position(s)") <> fail,
>     PositionSublist(cw[2][1], "row 2, col 1") <> fail];
[ true, true, true, true ]
gap> fnDupSkew := WriteRaw("dup_skew.mtx", Concatenation(
>   "%%MatrixMarket matrix coordinate integer skew-symmetric\n",
>   "% Field: GF(5)\n",
>   "2 2 2\n",
>   "2 1 2\n",
>   "2 1 3\n"));;
gap> cw := CaptureWarns(function() return ReadMTXE(fnDupSkew); end);;
gap> [cw[1][3] = NullMat(2, 2, GF(5)), Length(cw[2]) = 1,
>     PositionSublist(cw[2][1], "1 position(s) became zero") <> fail];
[ true, true, true ]

# 9e. complex (pair=3) and hermitian duplicates
gap> fnDupCplx := WriteRaw("dup_cplx.mtx", Concatenation(
>   "%%MatrixMarket matrix coordinate complex general\n",
>   "% Field: GF(5)\n",
>   "1 2 4\n",
>   "1 1 2 1\n",
>   "1 1 3 4\n",
>   "1 2 1 2\n",
>   "1 2 2 3\n"));;
gap> cw := CaptureWarns(function() return ReadMTXE(fnDupCplx); end);;
gap> [cw[1][3] = One(GF(5)) * [[0,0,3,0]], Length(cw[2]) = 1,
>     PositionSublist(cw[2][1], "2 position(s)") <> fail,
>     PositionSublist(cw[2][1], "1 position(s) became zero") <> fail];
[ true, true, true, true ]
gap> fnDupHerm := WriteRaw("dup_herm.mtx", Concatenation(
>   "%%MatrixMarket matrix coordinate complex hermitian\n",
>   "% Field: GF(5)\n",
>   "2 2 3\n",
>   "1 1 2 0\n",
>   "2 1 1 2\n",
>   "2 1 2 1\n"));;
gap> cw := CaptureWarns(function() return ReadMTXE(fnDupHerm); end);;
gap> [cw[1][3] = One(GF(5)) * [[2,0,3,2],[3,3,0,0]], Length(cw[2]) = 1,
>     PositionSublist(cw[2][1], "1 position(s)") <> fail,
>     PositionSublist(cw[2][1], "0 position(s) became zero") <> fail];
[ true, true, true, true ]

# 9f. GF(4) VectorInt duplicates (1 + a = a^2, and (a^2) + (a^2) = 0)
gap> fnDup4 := WriteRaw("dup_gf4_vec.mtx", Concatenation(
>   "%%MatrixMarket matrix coordinate integer general\n",
>   "% Field: GF(2^2) PrimitiveP(x): x^2+x+1 Format: VectorInt\n",
>   "1 2 4\n",
>   "1 1 1\n",
>   "1 1 2\n",
>   "1 2 3\n",
>   "1 2 3\n"));;
gap> cw := CaptureWarns(function() return ReadMTXE(fnDup4); end);;
gap> [cw[1][3] = [[PrimitiveRoot(GF(4)) ^ 2, Zero(GF(4))]], Length(cw[2]) = 1,
>     PositionSublist(cw[2][1], "2 position(s)") <> fail,
>     PositionSublist(cw[2][1], "1 position(s) became zero") <> fail];
[ true, true, true, true ]

# 9g. pair=2 (grouped columns) duplicates summed before intercalated conversion
gap> fnDupPair2 := WriteRaw("dup_pair2.mtx", Concatenation(
>   "%%MatrixMarket matrix coordinate integer general\n",
>   "% Field: GF(5)\n",
>   "1 4 5\n",
>   "1 1 2\n",
>   "1 1 4\n",
>   "1 3 2\n",
>   "1 3 3\n",
>   "1 4 4\n"));;
gap> cw := CaptureWarns(function() return ReadMTXE(fnDupPair2, 2); end);;
gap> [cw[1][2] = 1, cw[1][3] = One(GF(5)) * [[1, 0, 0, 4]], Length(cw[2]) = 1,
>     PositionSublist(cw[2][1], "2 position(s)") <> fail,
>     PositionSublist(cw[2][1], "1 position(s) became zero") <> fail];
[ true, true, true, true, true ]
gap> STOP_TEST("mtx_variants.tst", 1);
