# Implementations for QDistRnd: finding an upper bound on the distance of a
# quantum code linear over a Galois field F (for qubit codes F is GF(2)).
#
# Written by
# Vadim A. Shabashov <vadim.art.shabashov@gmail.com>
# Valerii K. Kozin <kozin.valera@gmail.com>
# Leonid P. Pryadko <leonid.pryadko@gmail.com>

InstallGlobalFunction("QDR_AverageCalc",
function(mult)
    if not IsList(mult) or Length(mult) = 0 then
        Error("QDR_AverageCalc: input must be a non-empty list");
    fi;
    return 1.0 * Sum(mult) / Length(mult);
end);


InstallGlobalFunction("QDR_SymplVecWeight",
function(vec, F)
    local wgt, i, len, zero;

    if not IsList(vec) then
        Error("QDR_SymplVecWeight: first argument must be a vector");
    fi;
    if not IsField(F) then
        Error("QDR_SymplVecWeight: second argument must be a field");
    fi;
    len := Length(vec);
    if not IsEvenInt(len) then
        Error("QDR_SymplVecWeight: vector must have even length, got ", len);
    fi;
    if len = 0 then
        return 0;
    fi;

    if IsFFE(vec[1]) then
        if Characteristic(vec[1]) <> Characteristic(F) then
            Error("QDR_SymplVecWeight: char ", Characteristic(vec[1]),
                  " does not match field ", F);
        fi;
        zero := Zero(F);
    else
        zero := Zero(vec[1]);
    fi;

    wgt := 0;
    for i in [1 .. len / 2] do
        if vec[2 * i - 1] <> zero or vec[2 * i] <> zero then
            wgt := wgt + 1;
        fi;
    od;

    return wgt;
end);


InstallGlobalFunction("QDR_WeightMat",
function(mat)
    local NonZeroElem, i, dims;

    if mat = [] then
        return 0;
    fi;
    if not IsMatrix(mat) then
        Error("QDR_WeightMat: argument must be a matrix");
    fi;
    dims := DimensionsMat(mat);
    if dims = fail then
        Error("QDR_WeightMat: argument must be a matrix");
    fi;
    NonZeroElem := 0;
    for i in [1 .. dims[1]] do
        NonZeroElem := NonZeroElem + WeightVecFFE(mat[i]);
    od;
    return NonZeroElem;
end);


InstallGlobalFunction("QDR_DoProbOut",
function(mult, n, num)
    local s0, s1, s2;

    Print("<n>=", QDR_AverageCalc(mult));
    s0 := Length(mult);
    if s0 > 1 then
        s1 := Sum(mult);
        s2 := Sum(mult, x -> x ^ 2);
        Print(" X^2_", s0 - 1, "=", Float(s2 * s0 - s1 ^ 2) / s1, "\n");
        # Map to multinomial distribution (divide by total); quantity is
        # expected to follow chi^2 with s0 - 1 degrees of freedom.
    else
        Print("\n");
    fi;
end);


InstallGlobalFunction("QDR_ParseFieldStr",
function(str)
    local body, q, parts, base, exp;

    if IsString(str) and EndsWith(str, ")") then
        if StartsWith(str, "Z(") then
            body := str{[3 .. Length(str) - 1]};
            q := Int(body);
            if IsInt(q) and q > 0 and IsPrimeInt(q) then
                return GF(q);
            else
                Print("\n Argument of ", str, " should be a positive prime\n");
            fi;
        elif StartsWith(str, "GF(") then
            body := str{[4 .. Length(str) - 1]};
            q := Int(body);
            if IsInt(q) then
                if q > 0 and IsPrimePowerInt(q) then
                    return GF(q);
                fi;
            else
                parts := SplitString(body, "^");
                if Number(body, ch -> ch = '^') = 1 and Length(parts) = 2 then
                    base := Int(parts[1]);
                    exp := Int(parts[2]);
                    if IsInt(base) and IsInt(exp) and base > 0 and exp > 0 and
                       IsPrimePowerInt(base)
                    then
                        return GF(base ^ exp);
                    fi;
                fi;
            fi;
            Print("\n Argument of ", str, " should be a prime power\n");
        fi;
    fi;
    Error("\n QDR_ParseFieldStr: Invalid argument format str=", str,
          "\n valid format: 'GF(p)', 'Z(p)', 'GF(p^m)', 'GF(q)'",
          "\n with 'p' positive prime, 'm' positive integer, and 'q' a prime power\n");
end);


InstallGlobalFunction("QDR_ParsePolyStr",
function(F, str)
    local func, new_str;

    if not IsString(str) or Length(str) = 0 then
        Error("QDR_ParsePolyStr: polynomial string must be non-empty");
    fi;
    # Ensure `str` only contains allowed polynomial characters
    new_str := String(str);
    RemoveCharacters(new_str, "0123456789x*+-^");
    if Length(new_str) > 0 then
        Error("QDR_ParsePolyStr: invalid character(s) [", new_str,
              "] in polynomial ", str);
    fi;

    func := EvalString(Concatenation("""
      function(F)
        local x;
        x := Indeterminate(F,"x");
        return """, str, """;
      end
      """));
    return func(F);
end);


InstallGlobalFunction("QDR_FieldHeaderStr",
function(F)
    local m, poly, lis, i, j, b, str, out;

    if not (IsField(F) and IsFinite(F)) then
        Error("QDR_FieldHeaderStr: argument must be a finite field, got ", F);
    fi;
    m := DegreeFFE(PrimitiveElement(F)); # field GF(p^m)
    str := "";
    out := OutputTextString(str, false);
    SetPrintFormattingStatus(out, false);
    PrintTo(out, "% Field: ", F); # sufficient for a prime field
    if not IsPrimeField(F) then
        poly := DefiningPolynomial(F);
        lis := CoefficientsOfUnivariatePolynomial(poly);
        PrintTo(out, " PrimitiveP(x): ");
        for i in [0 .. m] do
            j := m - i; # degree
            b := IntFFESymm(lis[j + 1]);
            if b <> 0 then
                if AbsInt(b) <> 1 then
                    if b > 0 then
                        PrintTo(out, "+", b);
                    else
                        PrintTo(out, b);
                    fi;
                    if j > 1 then
                        PrintTo(out, "*x^", j);
                    elif j = 1 then
                        PrintTo(out, "*x");
                    fi;
                else
                    if b > 0 then
                        if j < m then
                            PrintTo(out, "+");
                        fi;
                    else
                        PrintTo(out, "-");
                    fi;
                    if j > 1 then
                        PrintTo(out, "x^", j);
                    elif j = 1 then
                        PrintTo(out, "x");
                    else
                        PrintTo(out, "1"); # j = 0 and abs(b) = 1
                    fi;
                fi;
            fi;
        od;
    fi;
    CloseStream(out);

    return str;
end);


InstallGlobalFunction("QDR_ProcessFieldHeader",
function(recs, optF)
    local m, F, Fp, poly, ic, is, a;

    if Length(recs) > 2 and Length(recs[1]) > 0 and recs[1][1] = '%' and
       recs[2] = "Field:"
    then
        F := QDR_ParseFieldStr(recs[3]);
        if not (IsField(F) and IsFinite(F)) then
            Error("invalid input file field '", recs[3], "' given\n");
        fi;
    fi;

    # compare with the field option
    if optF <> fail then
        if not (IsField(optF) and IsFinite(optF)) then
            Error("invalid option 'field'=", optF, "\n");
        else
            if IsBound(F) then
                if F <> optF then
                    Error("field mismatch: file='", F, "' given='", optF, "'\n");
                fi;
            else
                F := optF;
            fi;
        fi;
    elif not IsBound(F) then
        F := GF(2);
    fi;

    # check if a PrimitiveP is specified (only if the field is not prime).
    if IsPrimeField(F) then
        return [F, 1, 0]; # field, degree=1, format="AdditiveInt"
    fi;
    ic := 1;
    is := 1; # set default conversion degree
    if Length(recs) > 3 then # analyze primitive polynomial
        if StartsWith(recs[4], "PrimitiveP(x)") then
            if Length(recs) = 4 then
                Error("Polynomial must be separated by space(s) ", recs[4], "\n");
            fi;
            if not EndsWith(recs[4], "):") then
                Error("Invalid entry ", recs[4], "\n");
            fi;

            poly := QDR_ParsePolyStr(recs[5]);

            if not IsUnivariatePolynomial(poly) then
                Error("Univariate polynomial expected ", recs[5], "\n");
            fi;
            Fp := PrimeField(F);
            poly := poly * One(Fp);
            if not IsPrimitivePolynomial(Fp, poly) then
                Error("Polynomial ", recs[5], " must be primitive in ", Fp, "\n");
            fi;
            m := DegreeFFE(PrimitiveElement(F));
            if not DegreeOfLaurentPolynomial(poly) = m then
                Error("Polynomial degree ", recs[5], " should be ", m, "\n");
            fi;
            a := PrimitiveRoot(F);
            for ic in [1 .. Size(F) - 2] do
                if Value(poly, a ^ ic) = Zero(Fp) then
                    break; # guaranteed to terminate since `poly` is primitive
                fi;
            od;
            is := 1 / ic mod (Size(F) - 1);
            Unbind(poly);
        fi;
    fi;

    # todo: process `format` here
    return [F, is, 2]; # field, degree, format="PowerInt"
end);


InstallGlobalFunction("QDR_ProcEntry",
function(str, fmt, FileName, LineNo)
    local ival, fval;

    if not IsString(str) or Length(str) = 0 then
        Error(FileName, ":", LineNo, ": Invalid entry '", str,
              "', expected an integer");
    fi;
    ival := Int(str);
    if ival = fail then
        Error(FileName, ":", LineNo, ": Invalid entry '", str,
              "', expected an integer");
    fi;
    if fmt[3] = 0 then
        fval := ival * One(fmt[1]);
    elif fmt[3] = 1 then
        if ival = -1 then
            fval := Zero(fmt[1]);
        else
            fval := PrimitiveElement(fmt[1]) ^ ival;
        fi;
    else
        Error("FormatIndex=", fmt[3], " value not supported\n");
    fi;
    return fval ^ fmt[2];
end);


InstallGlobalFunction("ReadMTXE",
function(StrPath, opt...)
    local infile, input, data, header, mtxFmt, mtxField, mtxSym, pair,
          line2, iCommentStart, iComment, nextToks, fmt, F,
          dimLineIdx, dimToks, rowsG, colsFile, colsG, nnz,
          entries, toks, G, G1, i,
          parseMtxBanner, parsePairOption, setEntry,
          readCoordEntries, readArrayEntries;

    parseMtxBanner := function(line)
        local b, obj, f, fld, sym;

        b := SplitString(line, "", " \t");
        if Length(b) <> 5 or b[1] <> "%%MatrixMarket" then
            Error("ReadMTXE: invalid MatrixMarket banner");
        fi;
        obj := LowercaseString(b[2]);
        f := LowercaseString(b[3]);
        fld := LowercaseString(b[4]);
        sym := LowercaseString(b[5]);
        if obj <> "matrix" then
            Error("ReadMTXE: unsupported object '", b[2],
                  "' (only 'matrix' is supported)");
        fi;
        if not (f in ["coordinate", "array"]) then
            Error("ReadMTXE: unsupported format '", b[3],
                  "' (expected 'coordinate' or 'array')");
        fi;
        if not (fld in ["integer", "pattern", "complex"]) then
            Error("ReadMTXE: unsupported field '", b[4],
                  "' (only integer, pattern, complex)");
        fi;
        if not (sym in ["general", "symmetric", "skew-symmetric", "hermitian"]) then
            Error("ReadMTXE: unsupported symmetry '", b[5], "'");
        fi;
        if f = "array" and fld = "pattern" then
            Error("ReadMTXE: 'array' format cannot have 'pattern' field");
        fi;
        if fld = "pattern" and (sym = "skew-symmetric" or sym = "hermitian") then
            Error("ReadMTXE: 'pattern' field cannot have '", sym, "' symmetry");
        fi;
        if sym = "hermitian" and fld <> "complex" then
            Error("ReadMTXE: 'hermitian' symmetry requires 'complex' field");
        fi;
        return [f, fld, sym];
    end;

    parsePairOption := function(optArgs, fld)
        local p;

        if Length(optArgs) > 1 then
            Error("ReadMTXE: too many arguments");
        elif Length(optArgs) = 1 then
            if not IsInt(optArgs[1]) then
                Error("ReadMTXE: pair must be an integer, got ", optArgs[1]);
            fi;
            p := optArgs[1];
            if fld = "complex" then
                if p <> 3 then
                    Error("ReadMTXE: complex matrix must have pair=3, not ", p);
                fi;
            elif not (p in [0, 1, 2]) then
                Error("ReadMTXE: ", fld, " matrix must have 0<=pair<=2, not ", p);
            fi;
            return p;
        else
            if fld = "complex" then
                return 3;
            else
                return 0;
            fi;
        fi;
    end;

    setEntry := function(r, c, val, lineNo)
        if not IsInt(r) or not IsInt(c) or r < 1 or r > rowsG or
           c < 1 or c > colsFile
        then
            Error("ReadMTXE: line ", lineNo, ": index (", r, ",", c,
                  ") out of range for ", rowsG, "x", colsFile);
        fi;
        if (mtxSym = "symmetric" or mtxSym = "hermitian") and r < c then
            Error("ReadMTXE: line ", lineNo, ": ", mtxSym,
                  " entry (", r, ",", c, ") must satisfy row >= col");
        elif mtxSym = "skew-symmetric" and r <= c then
            Error("ReadMTXE: line ", lineNo, ": skew-symmetric entry (",
                  r, ",", c, ") must satisfy row > col");
        fi;

        if pair <> 3 then
            G[r, c] := val;
            if mtxSym = "symmetric" and r <> c then
                G[c, r] := val;
            elif mtxSym = "skew-symmetric" then
                G[c, r] := -val;
            fi;
        else
            if mtxSym = "hermitian" and r = c and val[2] <> Zero(F) then
                Error("ReadMTXE: line ", lineNo, ": hermitian diagonal (",
                      r, ",", c, ") must have zero imag part");
            fi;
            G[r, 2 * c - 1] := val[1];
            G[r, 2 * c] := val[2];
            if mtxSym = "symmetric" and r <> c then
                G[c, 2 * r - 1] := val[1];
                G[c, 2 * r] := val[2];
            elif mtxSym = "skew-symmetric" then
                G[c, 2 * r - 1] := -val[1];
                G[c, 2 * r] := -val[2];
            elif mtxSym = "hermitian" and r <> c then
                G[c, 2 * r - 1] := val[1];
                G[c, 2 * r] := -val[2];
            fi;
        fi;
    end;

    readCoordEntries := function()
        local expectedToks, k, lineNo, t, r, c, val;

        if Length(entries) <> nnz then
            Error("ReadMTXE: declared ", nnz, " entries but found ",
                  Length(entries));
        fi;
        if mtxField = "pattern" then
            expectedToks := 2;
        elif mtxField = "integer" then
            expectedToks := 3;
        else
            expectedToks := 4;
        fi;
        for k in [1 .. Length(entries)] do
            lineNo := entries[k][1];
            t := entries[k][2];
            if Length(t) <> expectedToks then
                Error("ReadMTXE: line ", lineNo, ": expected ", expectedToks,
                      " tokens for ", mtxField, " entry, got ", Length(t));
            fi;
            r := Int(t[1]);
            c := Int(t[2]);
            if r = fail or c = fail then
                Error("ReadMTXE: line ", lineNo,
                      ": invalid coordinate indices '", t[1], " ", t[2], "'");
            fi;
            if mtxField = "pattern" then
                val := One(F);
            elif mtxField = "integer" then
                val := QDR_ProcEntry(t[3], fmt, StrPath, lineNo);
            else
                val := [QDR_ProcEntry(t[3], fmt, StrPath, lineNo),
                        QDR_ProcEntry(t[4], fmt, StrPath, lineNo)];
            fi;
            setEntry(r, c, val, lineNo);
        od;
    end;

    readArrayEntries := function()
        local expectedCount, expectedToks, idx, c, rStart, r, lineNo, t, val;

        if mtxSym = "general" then
            expectedCount := rowsG * colsFile;
        elif mtxSym = "skew-symmetric" then
            expectedCount := rowsG * (rowsG - 1) / 2;
        else
            expectedCount := rowsG * (rowsG + 1) / 2;
        fi;
        if Length(entries) <> expectedCount then
            Error("ReadMTXE: expected ", expectedCount, " array entries, got ",
                  Length(entries));
        fi;
        if mtxField = "complex" then
            expectedToks := 2;
        else
            expectedToks := 1;
        fi;
        idx := 0;
        for c in [1 .. colsFile] do
            if mtxSym = "general" then
                rStart := 1;
            elif mtxSym = "skew-symmetric" then
                rStart := c + 1;
            else
                rStart := c;
            fi;
            for r in [rStart .. rowsG] do
                idx := idx + 1;
                lineNo := entries[idx][1];
                t := entries[idx][2];
                if Length(t) <> expectedToks then
                    Error("ReadMTXE: line ", lineNo, ": expected ", expectedToks,
                          " token(s) for ", mtxField, " array entry, got ",
                          Length(t));
                fi;
                if mtxField = "complex" then
                    val := [QDR_ProcEntry(t[1], fmt, StrPath, lineNo),
                            QDR_ProcEntry(t[2], fmt, StrPath, lineNo)];
                else
                    val := QDR_ProcEntry(t[1], fmt, StrPath, lineNo);
                fi;
                setEntry(r, c, val, lineNo);
            od;
        od;
    end;

    if not IsString(StrPath) then
        Error("ReadMTXE: file path must be a string");
    fi;
    infile := InputTextFile(StrPath);
    if infile = fail then
        Error("ReadMTXE: cannot open file '", StrPath, "'");
    fi;
    input := ReadAll(infile);
    CloseStream(infile);
    if input = fail or Length(input) = 0 then
        Error("ReadMTXE: input file is empty");
    fi;

    RemoveCharacters(input, "\r");
    data := SplitString(input, "\n");
    if Length(data) < 2 then
        Error("ReadMTXE: input file is incomplete");
    fi;

    header := parseMtxBanner(data[1]);
    mtxFmt := header[1];
    mtxField := header[2];
    mtxSym := header[3];
    pair := parsePairOption(opt, mtxField);

    # Process optional `% Field:` header on line 2
    line2 := SplitString(data[2], "", " \t");
    if Length(line2) > 2 and Length(line2[1]) > 0 and line2[1][1] = '%' and
       line2[2] = "Field:"
    then
        iCommentStart := 3;
    else
        iCommentStart := 2;
    fi;
    fmt := QDR_ProcessFieldHeader(line2, ValueOption("field"));
    F := fmt[1];

    # Scan comment section (including blank lines before dimension line)
    iComment := iCommentStart - 1;
    while iComment < Length(data) do
        nextToks := SplitString(data[iComment + 1], "", " \t");
        if Length(nextToks) = 0 then
            iComment := iComment + 1;
            data[iComment] := "%"; # suppress empty comment lines
        elif nextToks[1][1] = '%' then
            iComment := iComment + 1;
        else
            break;
        fi;
    od;
    if iComment >= Length(data) then
        Error("ReadMTXE: input file is missing matrix dimension line");
    fi;

    # Parse matrix dimension line
    dimLineIdx := iComment + 1;
    dimToks := SplitString(data[dimLineIdx], "", " \t");
    if mtxFmt = "coordinate" then
        if Length(dimToks) <> 3 then
            Error("ReadMTXE: line ", dimLineIdx,
                  ": expected 'rows cols nnz' dimension line");
        fi;
        rowsG := Int(dimToks[1]);
        colsFile := Int(dimToks[2]);
        nnz := Int(dimToks[3]);
        if not IsInt(rowsG) or rowsG < 0 or not IsInt(colsFile) or
           colsFile < 0 or not IsInt(nnz) or nnz < 0
        then
            Error("ReadMTXE: line ", dimLineIdx,
                  ": dimensions and nnz must be non-negative integers");
        fi;
    else
        if Length(dimToks) <> 2 then
            Error("ReadMTXE: line ", dimLineIdx,
                  ": expected 'rows cols' dimension line for array format");
        fi;
        rowsG := Int(dimToks[1]);
        colsFile := Int(dimToks[2]);
        if not IsInt(rowsG) or rowsG < 0 or not IsInt(colsFile) or colsFile < 0 then
            Error("ReadMTXE: line ", dimLineIdx,
                  ": matrix dimensions must be non-negative integers");
        fi;
    fi;

    if mtxSym <> "general" and rowsG <> colsFile then
        Error("ReadMTXE: ", mtxSym, " matrix must be square (got ",
              rowsG, "x", colsFile, ")");
    fi;
    if pair in [1, 2] and not IsEvenInt(colsFile) then
        Error("ReadMTXE: pair=", pair,
              " requires an even number of columns, got ", colsFile);
    fi;
    if pair = 3 then
        colsG := 2 * colsFile;
    else
        colsG := colsFile;
    fi;

    # Collect non-blank data lines
    entries := [];
    for i in [dimLineIdx + 1 .. Length(data)] do
        toks := SplitString(data[i], "", " \t");
        if Length(toks) = 0 then
            continue;
        fi;
        if toks[1][1] = '%' then
            Error("ReadMTXE: line ", i,
                  ": unexpected comment line inside matrix data");
        fi;
        Add(entries, [i, toks]);
    od;

    if rowsG = 0 or colsG = 0 then
        G := [];
    else
        G := NullMat(rowsG, colsG, F);
    fi;

    if mtxFmt = "coordinate" then
        readCoordEntries();
    else
        readArrayEntries();
    fi;

    if pair = 2 then
        if G <> [] then
            G1 := TransposedMatMutable(G);
            G := [];
            for i in [1 .. colsG / 2] do
                Add(G, G1[i]);
                Add(G, G1[i + colsG / 2]);
            od;
            G := TransposedMatMutable(G);
        fi;
        pair := 1;
    elif pair = 3 then
        pair := 1;
    fi;
    return [F, pair, G, data{[iCommentStart .. iComment]}];
end);


InstallGlobalFunction("WriteMTXE",
function(StrPath, pair, G, comment...)
    local optF, F, dims, rows, cols, nonzero, i, row, pos, filename, out,
          mtxType, primEl;

    if not IsString(StrPath) then
        Error("WriteMTXE: file path must be a string");
    fi;
    if not (pair in [0, 1, 3]) then
        Error("WriteMTXE: parameter pair=", pair,
              " not supported, must be in {0, 1, 3}");
    fi;

    if not IsMatrix(G) then
        Error("WriteMTXE: G must be a non-empty matrix");
    fi;
    dims := DimensionsMat(G);
    if dims = fail then
        Error("WriteMTXE: G must be a non-empty matrix");
    fi;
    rows := dims[1];
    cols := dims[2];
    if pair in [1, 3] and not IsEvenInt(cols) then
        Error("WriteMTXE: pair=", pair,
              " requires an even number of columns, got ", cols);
    fi;

    # Unwrap single list of comment strings if provided
    if Length(comment) = 1 and IsList(comment[1]) and
       (not IsString(comment[1]) or
        (Length(comment[1]) = 0 and not IsStringRep(comment[1])))
    then
        comment := comment[1];
    fi;
    for i in [1 .. Length(comment)] do
        if not IsString(comment[i]) or
           (Length(comment[i]) = 0 and not IsStringRep(comment[i]))
        then
            Error("WriteMTXE: comment entry ", i, " must be a string");
        fi;
    od;

    # Resolve field option or infer from G
    optF := ValueOption("field");
    if optF <> fail then
        if not (IsField(optF) and IsFinite(optF)) then
            Error("WriteMTXE: invalid option 'field'=", optF);
        fi;
        F := optF;
        if IsFFE(G[1][1]) then
            if not IsSubset(F, DefaultFieldOfMatrix(G)) then
                Error("WriteMTXE: matrix entries are not in field ", F);
            fi;
        elif not IsPrime(Size(F)) then
            Error("WriteMTXE: extension field requires finite-field matrix entries");
        elif not ForAll(G, r -> ForAll(r, IsInt)) then
            Error("WriteMTXE: matrix entries must be finite-field elements or integers");
        fi;
    else
        if IsFFE(G[1][1]) then
            F := DefaultFieldOfMatrix(G);
        elif ForAll(G, r -> ForAll(r, IsInt)) then
            F := GF(2);
        else
            Error("WriteMTXE: matrix entries must be finite-field elements or integers");
        fi;
    fi;

    # Count non-zero entries according to `pair`
    nonzero := 0;
    if pair = 3 then
        for i in [1 .. rows] do
            nonzero := nonzero + QDR_SymplVecWeight(G[i], F);
        od;
    else
        for i in [1 .. rows] do
            nonzero := nonzero + WeightVecFFE(G[i]);
        od;
    fi;

    # Full file name with .mtx extension
    if EndsWith(UppercaseString(StrPath), ".MTX") then
        filename := StrPath;
    else
        filename := Concatenation(StrPath, ".mtx");
    fi;

    if pair = 3 then
        mtxType := "complex";
    else
        mtxType := "integer";
    fi;

    out := OutputTextFile(filename, false);
    if out = fail then
        Error("WriteMTXE: cannot open file '", filename, "' for writing\n");
    fi;
    SetPrintFormattingStatus(out, false);

    PrintTo(out, "%%MatrixMarket matrix coordinate ", mtxType, " general\n");
    if optF <> fail then
        PrintTo(out, QDR_FieldHeaderStr(F), "\n");
    fi;

    for i in [1 .. Length(comment)] do
        if Length(comment[i]) = 0 or comment[i][1] <> '%' then
            PrintTo(out, "% ", comment[i], "\n");
        else
            PrintTo(out, comment[i], "\n");
        fi;
    od;
    if IsPrime(Size(F)) then
        PrintTo(out, "% Values Z(", Size(F), ") are given\n");
    else
        PrintTo(out, "% Powers of GF(", Size(F),
                ") primitive element and -1 for Zero are given\n");
    fi;

    if pair < 3 then
        PrintTo(out, rows, " ", cols, " ", nonzero, "\n");
        if IsPrime(Size(F)) then
            for i in [1 .. rows] do
                row := G[i];
                pos := PositionNonZero(row, 0);
                while pos <= cols do
                    PrintTo(out, i, " ", pos, " ", Int(row[pos]), "\n");
                    pos := PositionNonZero(row, pos);
                od;
            od;
        else
            primEl := PrimitiveElement(F);
            for i in [1 .. rows] do
                row := G[i];
                pos := PositionNonZero(row, 0);
                while pos <= cols do
                    PrintTo(out, i, " ", pos, " ", LogFFE(row[pos], primEl), "\n");
                    pos := PositionNonZero(row, pos);
                od;
            od;
        fi;
    else # pair = 3
        PrintTo(out, rows, " ", cols / 2, " ", nonzero, "\n");
        if IsPrime(Size(F)) then
            for i in [1 .. rows] do
                row := G[i];
                pos := PositionNonZero(row, 0);
                while pos <= cols do
                    if IsEvenInt(pos) then
                        PrintTo(out, i, " ", pos / 2, " ", 0, " ",
                                Int(row[pos]), "\n");
                        pos := PositionNonZero(row, pos);
                    else
                        PrintTo(out, i, " ", (pos + 1) / 2, " ", Int(row[pos]),
                                " ", Int(row[pos + 1]), "\n");
                        pos := PositionNonZero(row, pos + 1);
                    fi;
                od;
            od;
        else
            primEl := PrimitiveElement(F);
            for i in [1 .. rows] do
                row := G[i];
                pos := PositionNonZero(row, 0);
                while pos <= cols do
                    if IsEvenInt(pos) then
                        PrintTo(out, i, " ", pos / 2, " ", -1, " ",
                                LogFFE(row[pos], primEl), "\n");
                        pos := PositionNonZero(row, pos);
                    else
                        if row[pos + 1] = Zero(F) then
                            PrintTo(out, i, " ", (pos + 1) / 2, " ",
                                    LogFFE(row[pos], primEl), " ", -1, "\n");
                        else
                            PrintTo(out, i, " ", (pos + 1) / 2, " ",
                                    LogFFE(row[pos], primEl), " ",
                                    LogFFE(row[pos + 1], primEl), "\n");
                        fi;
                        pos := PositionNonZero(row, pos + 1);
                    fi;
                od;
            od;
        fi;
    fi;

    CloseStream(out);
end);


InstallGlobalFunction("QDR_MakeH",
function(G, F)
    local dims, i, H, tmp;

    if G = [] then
        return [];
    fi;
    if not IsMatrix(G) then
        Error("QDR_MakeH: first argument must be a matrix");
    fi;
    dims := DimensionsMat(G);
    if dims = fail then
        Error("QDR_MakeH: first argument must be a matrix");
    fi;
    if not IsEvenInt(dims[2]) then
        Error("QDR_MakeH: G has odd number of columns (", dims[2], ")");
    fi;

    H := TransposedMatMutable(G);
    for i in [1 .. dims[2] / 2] do
        tmp := H[2 * i - 1];
        H[2 * i - 1] := -H[2 * i];
        H[2 * i] := tmp;
    od;

    return TransposedMatMutable(H);
end);


(function()
    local parseDebugBits, validateNum;

    parseDebugBits := function(opt, fname)
        local debug, bits, i;

        if Length(opt) > 1 then
            Error(fname, ": too many arguments");
        fi;
        debug := [0, 0, 0, 0];
        if Length(opt) = 1 then
            if not IsInt(opt[1]) or opt[1] < 0 then
                Error(fname, ": debug must be a non-negative integer, got ",
                      opt[1]);
            fi;
            bits := CoefficientsQadic(opt[1], 2);
            for i in [1 .. Minimum(4, Length(bits))] do
                debug[i] := bits[i];
            od;
        fi;
        return debug;
    end;

    validateNum := function(num, fname)
        if not IsInt(num) or num < 0 then
            Error(fname, ": num must be a non-negative integer, got ", num);
        fi;
    end;

    InstallGlobalFunction("DistRandCSS",
    function(GX, GZ, num, mindist, opt...)
        local DistBound, i, j, n, dimsX, dimsZ, FX, FZ, optF, F, debug,
              has_maxav, maxav, rX, rZ, k, pos, CodeWords, mult,
              VecCount, rounds, WZ, WZ1, WZ2, WX, dimsWZ, rowsWZ, colsWZ,
              TempVec, FirstVecFound, TempWeight, per;

        validateNum(num, "DistRandCSS");
        debug := parseDebugBits(opt, "DistRandCSS");

        if GX = [] and GZ = [] then
            Error("DistRandCSS: at least one of HX or HZ must be non-empty");
        fi;
        if GX <> [] then
            if not IsMatrix(GX) then
                Error("DistRandCSS: HX must be a matrix");
            fi;
            dimsX := DimensionsMat(GX);
            if dimsX = fail then
                Error("DistRandCSS: HX must be a matrix");
            fi;
            FX := DefaultFieldOfMatrix(GX);
            if FX = fail or not (IsField(FX) and IsFinite(FX)) then
                Error("DistRandCSS: HX must be a matrix over a finite field");
            fi;
        fi;
        if GZ <> [] then
            if not IsMatrix(GZ) then
                Error("DistRandCSS: HZ must be a matrix");
            fi;
            dimsZ := DimensionsMat(GZ);
            if dimsZ = fail then
                Error("DistRandCSS: HZ must be a matrix");
            fi;
            FZ := DefaultFieldOfMatrix(GZ);
            if FZ = fail or not (IsField(FZ) and IsFinite(FZ)) then
                Error("DistRandCSS: HZ must be a matrix over a finite field");
            fi;
        fi;
        if GX <> [] and GZ <> [] then
            if dimsX[2] <> dimsZ[2] then
                Error("DistRandCSS: column count mismatch: HX=", dimsX[2],
                      ", HZ=", dimsZ[2]);
            fi;
            if Characteristic(FX) <> Characteristic(FZ) then
                Error("DistRandCSS: characteristic mismatch: HX=",
                      Characteristic(FX), ", HZ=", Characteristic(FZ));
            fi;
            n := dimsX[2];
        elif GX <> [] then
            n := dimsX[2];
        else
            n := dimsZ[2];
        fi;

        optF := ValueOption("field");
        if optF <> fail then
            if not (IsField(optF) and IsFinite(optF)) then
                Error("DistRandCSS: invalid option 'field'=", optF);
            fi;
            if GX <> [] and not IsSubset(optF, FX) then
                Error("DistRandCSS: HX entries are not in field ", optF);
            fi;
            if GZ <> [] and not IsSubset(optF, FZ) then
                Error("DistRandCSS: HZ entries are not in field ", optF);
            fi;
            F := optF;
        elif GX <> [] and GZ <> [] then
            F := GF(Characteristic(FX) ^
                    LcmInt(DegreeOverPrimeField(FX), DegreeOverPrimeField(FZ)));
        elif GX <> [] then
            F := FX;
        else
            F := FZ;
        fi;

        has_maxav := ValueOption("maxav") <> fail;
        if has_maxav then
            maxav := Float(ValueOption("maxav"));
        fi;

        rX := 0;
        if GX <> [] then
            rX := RankMat(GX);
        fi;
        rZ := 0;
        if GZ <> [] then
            rZ := RankMat(GZ);
        fi;

        if debug[2] = 1 and rX > 0 and rZ > 0 then
            if QDR_WeightMat(GX * TransposedMat(GZ)) > 0 then
                Error("DistRandCSS: input matrices should have orthogonal rows!\n");
            fi;
        fi;

        k := n - rX - rZ;
        if k <= 0 then
            if debug[1] = 1 then
                Print("[[", n, ",0,infinity]];  Field: ", F, "\n");
            fi;
            return infinity;
        fi;

        if rX = 0 then
            if 1 <= mindist then
                if debug[1] = 1 then
                    Print("\n", "Distance 1<=", mindist,
                          " too small, exiting!\n");
                fi;
                return -1;
            fi;
            if debug[1] = 1 then
                if rZ = 0 then
                    j := 1;
                else
                    WX := NullspaceMat(TransposedMatMutable(GZ));
                    j := PositionNonZero(WX[1], 0);
                fi;
                FirstVecFound := ListWithIdenticalEntries(n, Zero(F));
                FirstVecFound[j] := One(F);
                Print("0 rounds of ", num, " were made.\n");
                if n <= 100 then
                    Print("First vector found with lowest weight:\n");
                    Display([FirstVecFound]);
                fi;
                Print("Minimum weight vector found 1 times\n");
                Print("[[", n, ",", k, ",1]];  Field: ", F, "\n");
            fi;
            if debug[4] = 1 then
                QDR_DoProbOut([1], n, 0);
            fi;
            return 1;
        fi;

        WZ := NullspaceMat(TransposedMatMutable(GX));
        if rZ = 0 then
            WX := [];
        else
            WX := NullspaceMat(TransposedMatMutable(GZ));
        fi;
        dimsWZ := DimensionsMat(WZ);
        rowsWZ := dimsWZ[1];
        colsWZ := dimsWZ[2];
        DistBound := colsWZ + 1;
        VecCount := 0;
        CodeWords := [];
        mult := [];
        rounds := 0;

        for i in [1 .. num] do
            rounds := i;
            per := Random(SymmetricGroup(colsWZ));
            WZ1 := PermutedCols(WZ, per);
            WZ2 := TriangulizedMat(WZ1);
            WZ2 := PermutedCols(WZ2, Inverse(per));
            for j in [1 .. rowsWZ] do
                TempVec := WZ2[j];
                TempWeight := WeightVecFFE(TempVec);
                if TempWeight > 0 and TempWeight <= DistBound then
                    if rZ = 0 or WeightVecFFE(WX * TempVec) > 0 then
                        if debug[2] = 1 then
                            if WeightVecFFE(GX * TempVec) > 0 then
                                Print("\nError: codeword found is not orthogonal ",
                                      "to rows of HX!\n");
                                if colsWZ <= 100 then
                                    Print("The improper vector is:\n");
                                    Display(TempVec);
                                fi;
                                Error("\n");
                            fi;
                        fi;

                        if TempWeight < DistBound then
                            DistBound := TempWeight;
                            VecCount := 1;
                            if debug[4] = 1 or has_maxav then
                                CodeWords := [TempVec];
                                mult := [1];
                            fi;
                            if debug[1] = 1 then
                                FirstVecFound := TempVec;
                            fi;
                        elif TempWeight = DistBound then
                            VecCount := VecCount + 1;
                            if debug[4] = 1 or has_maxav then
                                pos := Position(CodeWords, TempVec);
                                if pos = fail and Length(mult) < 100 then
                                    Add(CodeWords, TempVec);
                                    Add(mult, 1);
                                elif pos <> fail then
                                    mult[pos] := mult[pos] + 1;
                                fi;
                            fi;
                        fi;

                        if DistBound <= mindist then
                            if debug[1] = 1 then
                                Print("\n", "Distance ", DistBound, "<=", mindist,
                                      " too small, exiting!\n");
                            fi;
                            return -DistBound;
                        fi;
                    fi;
                fi;
            od;

            if debug[3] = 1 and RemInt(i, 200) = 0 then
                Print("Round ", i, " of ", num, "; lowest wgt = ", DistBound,
                      " count=", VecCount, "\n");
                if debug[4] = 1 and Length(mult) > 0 then
                    Print("Average number of times vectors with the lowest weight ",
                          "were found = ", QDR_AverageCalc(mult), "\n");
                    Print("Number of different vectors = ", Length(mult), "\n");
                fi;
            fi;

            if has_maxav and Length(mult) > 0 then
                if QDR_AverageCalc(mult) > maxav then
                    break;
                fi;
            fi;
        od;

        if debug[1] = 1 then
            Print(rounds, " rounds of ", num, " were made.\n");
            if VecCount > 0 and colsWZ <= 100 then
                Print("First vector found with lowest weight:\n");
                Display([FirstVecFound]);
            fi;
            Print("Minimum weight vector found ", VecCount, " times\n");
            Print("[[", colsWZ, ",", k, ",", DistBound, "]];  Field: ", F, "\n");
        fi;

        if debug[4] = 1 and Length(mult) > 0 then
            QDR_DoProbOut(mult, colsWZ, rounds);
        fi;

        return DistBound;
    end);


    InstallGlobalFunction("DistRandStab",
    function(G, num, mindist, opt...)
        local optF, FG, F, debug, has_maxav, maxav, dims, n, H, rG, k,
              CodeWords, mult, TempPos, i, j, W, V, dimsW, rows, cols,
              DistBound, FirstVecFound, VecCount, rounds, per, W1, W2,
              TempVec, TempWeight;

        validateNum(num, "DistRandStab");
        debug := parseDebugBits(opt, "DistRandStab");

        if G = [] then
            Error("DistRandStab: generator matrix G must be non-empty");
        fi;
        if not IsMatrix(G) then
            Error("DistRandStab: G must be a matrix");
        fi;
        dims := DimensionsMat(G);
        if dims = fail then
            Error("DistRandStab: G must be a matrix");
        fi;
        if not IsEvenInt(dims[2]) then
            Error("DistRandStab: G must have an even number of columns, got ",
                  dims[2]);
        fi;
        n := dims[2] / 2;

        FG := DefaultFieldOfMatrix(G);
        if FG = fail or not (IsField(FG) and IsFinite(FG)) then
            Error("DistRandStab: G must be a matrix over a finite field");
        fi;
        optF := ValueOption("field");
        if optF <> fail then
            if not (IsField(optF) and IsFinite(optF)) then
                Error("DistRandStab: invalid option 'field'=", optF);
            fi;
            if not IsSubset(optF, FG) then
                Error("DistRandStab: matrix entries are not in field ", optF);
            fi;
            F := optF;
        else
            F := FG;
        fi;

        has_maxav := ValueOption("maxav") <> fail;
        if has_maxav then
            maxav := Float(ValueOption("maxav"));
        fi;

        H := QDR_MakeH(G, F);
        rG := RankMat(G);

        if debug[2] = 1 and rG > 0 then
            if QDR_WeightMat(G * TransposedMat(H)) > 0 then
                Error("\nProblem with orthogonality GH^T!\n");
            fi;
        fi;

        k := n - rG;
        if k <= 0 then
            if debug[1] = 1 then
                Print("[[", n, ",0,infinity]];  Field: ", F, "\n");
            fi;
            return infinity;
        fi;

        if rG = 0 then
            if 1 <= mindist then
                if debug[1] = 1 then
                    Print("\nThe found distance 1<=", mindist,
                          " too small, exiting!\n");
                fi;
                return -1;
            fi;
            if debug[1] = 1 then
                FirstVecFound := ListWithIdenticalEntries(2 * n, Zero(F));
                FirstVecFound[1] := One(F);
                Print("0 rounds of ", num, " were made.\n");
                if 2 * n <= 100 then
                    Print("First vector found with lowest weight:\n");
                    Display([FirstVecFound]);
                fi;
                Print("Minimum weight vector found 1 times\n");
                Print("[[", n, ",", k, ",1]];  Field: ", F, "\n");
            fi;
            if debug[4] = 1 then
                QDR_DoProbOut([1], 2 * n, 0);
            fi;
            return 1;
        fi;

        # Vector spaces W and V orthogonal to rows of H and G respectively
        W := NullspaceMat(TransposedMatMutable(H));
        V := NullspaceMat(TransposedMatMutable(G));
        dimsW := DimensionsMat(W);
        rows := dimsW[1];
        cols := dimsW[2];

        DistBound := n + 1;
        VecCount := 0;
        CodeWords := [];
        mult := [];
        rounds := 0;

        for i in [1 .. num] do
            rounds := i;
            per := Random(SymmetricGroup(cols));
            W1 := PermutedCols(W, per);
            W2 := TriangulizedMat(W1);
            W2 := PermutedCols(W2, Inverse(per));

            for j in [1 .. rows] do
                TempVec := W2[j];
                TempWeight := QDR_SymplVecWeight(TempVec, F);

                if TempWeight > 0 and TempWeight <= DistBound then
                    if WeightVecFFE(V * TempVec) > 0 then
                        if debug[2] = 1 then
                            if WeightVecFFE(H * TempVec) > 0 then
                                Print("\nSomething wrong: cw found is not ",
                                      "orthogonal to rows of H!\n");
                                if Length(TempVec) <= 100 then
                                    Print("The improper vector is:\n");
                                    Display(TempVec);
                                fi;
                                Error("\n");
                            fi;
                        fi;

                        if TempWeight < DistBound then
                            DistBound := TempWeight;
                            VecCount := 1;
                            if debug[4] = 1 or has_maxav then
                                CodeWords := [TempVec];
                                mult := [1];
                            fi;
                            if debug[1] = 1 then
                                FirstVecFound := TempVec;
                            fi;
                        elif TempWeight = DistBound then
                            VecCount := VecCount + 1;
                            if debug[4] = 1 or has_maxav then
                                TempPos := Position(CodeWords, TempVec);
                                if TempPos = fail and Length(mult) < 100 then
                                    Add(CodeWords, TempVec);
                                    Add(mult, 1);
                                elif TempPos <> fail then
                                    mult[TempPos] := mult[TempPos] + 1;
                                fi;
                            fi;
                        fi;

                        if DistBound <= mindist then
                            if debug[1] = 1 then
                                Print("\n", "The found distance ", DistBound,
                                      "<=", mindist, " too small, exiting!\n");
                            fi;
                            return -DistBound;
                        fi;
                    fi;
                fi;
            od;

            if debug[3] = 1 and RemInt(i, 200) = 0 then
                Print("Round ", i, " of ", num, "; lowest wgt = ", DistBound,
                      " count=", VecCount, "\n");
                if debug[4] = 1 and Length(mult) > 0 then
                    Print("Average number of times vectors with the lowest ",
                          "weight were found = ", QDR_AverageCalc(mult), "\n");
                    Print("Number of different vectors = ", Length(mult), "\n");
                fi;
            fi;

            if has_maxav and Length(mult) > 0 then
                if QDR_AverageCalc(mult) > maxav then
                    break;
                fi;
            fi;
        od;

        if debug[1] = 1 then
            Print(rounds, " rounds of ", num, " were made.\n");
            if VecCount > 0 and cols <= 100 then
                Print("First vector found with lowest weight:\n");
                Display([FirstVecFound]);
            fi;
            Print("Minimum weight vector found ", VecCount, " times\n");
            Print("[[", n, ",", k, ",", DistBound, "]];  Field: ", F, "\n");
        fi;

        if debug[4] = 1 and Length(mult) > 0 then
            QDR_DoProbOut(mult, cols, rounds);
        fi;

        return DistBound;
    end);
end)();


InstallGlobalFunction("QDR_DoCirc",
function(poly, m, n, F)
    local v, perm, j, deg, mat;

    if not IsInt(m) or m < 0 then
        Error("QDR_DoCirc: m must be a non-negative integer, got ", m);
    fi;
    if not IsInt(n) or n < 1 then
        Error("QDR_DoCirc: n must be a positive integer, got ", n);
    fi;
    v := CoefficientsOfUnivariatePolynomial(poly);
    deg := Length(v);
    if deg > n then
        Error("QDR_DoCirc: polynomial has ", deg,
              " coefficients, exceeding n=", n);
    fi;
    if m = 0 then
        return [];
    fi;
    if n > deg then
        v := Concatenation(v, ListWithIdenticalEntries(n - deg, Zero(F)));
    fi;
    mat := [v];
    perm := Concatenation([n], [1 .. n - 1]);
    for j in [2 .. m] do
        v := v{perm};
        v := v{perm}; # shift by 2 positions for a two-block quantum code
        Add(mat, v);
    od;
    return mat;
end);
