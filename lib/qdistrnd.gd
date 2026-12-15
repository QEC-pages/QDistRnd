# Declarations for QDistRnd: finding an upper bound on the distance of a
# quantum code linear over a Galois field F (for qubit codes F is GF(2)).
#
# Written by
# Vadim A. Shabashov <vadim.art.shabashov@gmail.com>
# Valerii K. Kozin <kozin.valera@gmail.com>
# Leonid P. Pryadko <leonid.pryadko@gmail.com>

#! @Chapter AllFunctions

#! @Section DistanceFunctions

#! @Description
#!  Computes an upper bound on the distance $d_Z$ of the $q$-ary CSS code
#!  with stabilizer generator matrices $H_X$, $H_Z$ whose rows are assumed
#!  to be orthogonal (**orthogonality is not verified** unless the 1st bit
#!  of `debug` is set).
#!  Details of the input parameters:
#!  * `HX`, `HZ`: the input matrices with elements in the Galois `field`
#!    $F$ (at least one must be non-empty; both must have the same number
#!    of columns $n$ if non-empty).
#!  * `num`: non-negative integer number of information sets to construct
#!    (should be large).
#!  * `mindist`: the algorithm stops when distance equal to or below
#!    `mindist` is found and returns the result with a negative sign. Set
#!    `mindist` to 0 if you want the actual distance.
#!  * `debug`: optional non-negative integer argument containing debug
#!    bitmap (default: `0`):
#!    * 1 (0th bit set): print 1st of the vectors found and code summary
#!    * 2 (1st bit set): check orthogonality of input matrices and of each
#!      candidate codeword of weight $\le$ current bound
#!    * 4 (2nd bit set): show occasional progress update
#!    * 8 (3rd bit set): maintain codeword count and estimate the success
#!      probability
#!  * `field` (Options stack): Galois field. If omitted, inferred from
#!    `HX` and `HZ` (defaulting to $\mathop{\rm GF}(2)$ for binary
#!    matrices). If specified, all entries of `HX` and `HZ` must lie in
#!    `field`.
#!  * `maxav` (Options stack): if set, terminate when
#!    $\langle n\rangle$&gt;`maxav`, see Section <Ref Sect="Section_Empirical"/>.
#!    Not set by default.
#!
#!  Edge cases: if $k = n - \mathrm{rank}(H_X) - \mathrm{rank}(H_Z) \le 0$,
#!  there are no logical operators and `infinity` is returned. If
#!  $\mathrm{rank}(H_Z) = 0$ and $\mathrm{rank}(H_X) &lt; n$, the classical
#!  distance of $\ker(H_X)$ is computed. If $\mathrm{rank}(H_X) = 0$ and
#!  $\mathrm{rank}(H_Z) &lt; n$, the exact distance is $1$ (returns `-1` if
#!  `mindist` $\ge 1$, otherwise `1`).
#!
#!  See Section <Ref Sect="Section_SimpleVersion"/> for the description of
#!  the algorithm.
#! @Arguments HX, HZ, num, mindist[, debug] : field:=GF(2), maxav:=fail
#! @Returns An upper bound on the CSS distance $d_Z$ (or `infinity` if $k \le 0$)
DeclareGlobalFunction("DistRandCSS");

#! @Description
#!  Computes an upper bound on the distance $d$ of the $F$-linear
#!  stabilizer code with generator matrix $G$ whose rows are assumed to be
#!  symplectic-orthogonal, see Section
#!  <Ref Subsect="Subsection_AlgorithmGeneric"/> (**orthogonality is not
#!  verified** unless the 1st bit of `debug` is set).
#!
#!  Details of the input parameters:
#!  * `G`: the non-empty input matrix with elements in the Galois `field`
#!    $F$ with $2n$ columns $(a_1,b_1,a_2,b_2,\ldots,a_n,b_n)$.
#!
#!  The remaining arguments and options are identical to those in
#!  `DistRandCSS` (<Ref Sect="Section_DistanceFunctions"/>):
#!  * `num`: non-negative integer number of information sets to construct
#!    (should be large).
#!  * `mindist`: the algorithm stops when distance equal to or smaller
#!    than `mindist` is found; set it to 0 if you want the actual distance.
#!  * `debug`: optional non-negative integer argument containing debug
#!    bitmap (default: `0`):
#!    * 1 (0th bit set): print 1st of the vectors found and code summary
#!    * 2 (1st bit set): check orthogonality of input matrix and of each
#!      candidate codeword of weight $\le$ current bound
#!    * 4 (2nd bit set): show occasional progress update
#!    * 8 (3rd bit set): maintain codeword count and estimate the success
#!      probability
#!  * `field` (Options stack): Galois field. If omitted, inferred from
#!    `G` via `DefaultFieldOfMatrix(G)`. If specified, all entries of `G`
#!    must lie in `field`.
#!  * `maxav` (Options stack): if set, terminate when
#!    $\langle n\rangle$&gt;`maxav`, see Section <Ref Sect="Section_Empirical"/>.
#!    Not set by default.
#!
#!  Edge cases: if $k = n - \mathrm{rank}(G) \le 0$, there are no logical
#!  operators and `infinity` is returned. If $\mathrm{rank}(G) = 0$, the
#!  exact distance is $1$ (returns `-1` if `mindist` $\ge 1$, otherwise `1`).
#! @Arguments G, num, mindist[, debug] : field:=GF(2), maxav:=fail
#! @Returns An upper bound on the code distance $d$ (or `infinity` if $k \le 0$)
DeclareGlobalFunction("DistRandStab");


#! @Section IOFunctions

#! @Returns a list [`field`, `pair`, `Matrix`, `array_of_comment_strings`]
#! @Arguments FilePath [,pair] : field:=GF(2)
#!
#! @Description Read a matrix from an MTX or MTXE file, supporting all
#! compatible NIST Matrix Market eXchange formats as well as the extended
#! format for finite Galois fields and two-block matrices $(A|B)$ with
#! columns $A=(a_1, a_2, \ldots, a_n)$ and $B=(b_1, b_2, \ldots, b_n)$,
#! see Chapter <Ref Chap="Chapter_FileFormat"/>.
#!
#! * `FilePath`: name of an existing file storing the matrix.
#! * `pair` (optional integer argument): specifies column ordering; must
#!   correlate with the `type` field in the file header:
#!   * `pair=0`: regular single-block matrices (e.g., CSS) with
#!     `type=integer` or `pattern` (default for non-`complex` files).
#!   * `pair=1`: intercalated columns $(a_1, b_1, a_2, b_2, \ldots)$ with
#!     `type=integer` or `pattern`.
#!   * `pair=2`: grouped columns
#!     $(a_1, a_2, \ldots, a_n\; b_1, b_2, \ldots, b_n)$ with `type=integer`
#!     or `pattern`.
#!   * `pair=3`: the only option for `type=complex` (and its default),
#!     with elements specified as "complex" pairs $(a, b)$.
#! * `field` (Options stack): Galois field, default $\mathop{\rm GF}(2)$.
#!   **Must** match that given in the file (if any).
#!
#! __Notice__: with `pair=1` and `pair=2`, the number of matrix columns
#! specified in the file must be even, twice the block length of the code.
#! **This version of the format is deprecated and should be avoided.**
#! Both `pair=2` and `pair=3` matrices are returned converted to `pair=1`.
#!
#! The 1st line of the file must be a valid MatrixMarket banner:
#! @BeginCode LineOne
#! %%MatrixMarket matrix format type symmetry
#! @EndCode
#! @InsertCode LineOne
#! where `%%MatrixMarket` is matched case-sensitively and the remaining
#! four keywords are matched case-insensitively:
#! * `format`: `coordinate` (sparse) or `array` (dense, column-major order).
#! * `type`: `integer`, `pattern` (implicit entries equal to `One(field)`),
#!   or `complex`. The `real` type is strictly rejected.
#! * `symmetry`: `general`, `symmetric`, `skew-symmetric`, or `hermitian`.
#!   Non-`general` matrices must be square and store only lower-triangle
#!   entries ($i \ge j$, or $i &gt; j$ for `skew-symmetric`); NIST invalid
#!   combinations (`array` with `pattern`, `pattern` with
#!   `skew-symmetric` or `hermitian`, and `hermitian` with non-`complex`)
#!   are rejected.
#!
#! The 2nd line (optional) may contain:
#! @BeginCode LineTwoA
#! % Field: valid_field_name_in_GAP
#! @EndCode
#! @InsertCode LineTwoA
#! or
#! @BeginCode LineTwoB
#! % Field: valid_field_name_in_GAP PrimitiveP(x): polynomial
#! @EndCode
#! @InsertCode LineTwoB
#!
#! Any additional entries in the second line are silently ignored. By
#! default, $\mathop{\rm GF}(2)$ is assumed; the default can be overridden
#! by the optional `field` argument. If the field is specified both in the
#! file and by the optional argument, the corresponding values must match.
#! Primitive polynomial (if any) is only checked in the case of an
#! extension field; it is silently ignored for a prime field.
#!
#! See Chapter <Ref Chap="Chapter_FileFormat"/> for the details of how the
#! elements of the field are represented depending on whether the field is
#! a prime field ($q$ a prime) or an extension field with $q=p^m$, $p$
#! prime, and $m &gt; 1$.
DeclareGlobalFunction("ReadMTXE");

#! @Arguments StrPath, pair, matrix [,comment[,comment]] : field:=GF(2)
#! @Returns no output
#! @Description
#! Export a `matrix` in Extended MatrixMarket (`coordinate` `general`)
#! format, with column storage controlled by `pair`.
#!
#! * `StrPath`: name of the file to be created. If `StrPath` does not end
#!   with `.mtx` (case-insensitive), `.mtx` is appended automatically.
#! * `pair`: integer in `{0, 1, 3}` controlling column storage:
#!   - `pair=0`: regular matrices (e.g., CSS) with `type=integer`.
#!   - `pair=1`: intercalated columns $(a_1, b_1, a_2, b_2, \ldots)$ with
#!     `type=integer` (**deprecated**).
#!   - `pair=2`: grouped columns with `type=integer` **(not supported)**.
#!   - `pair=3`: columns specified in pairs with `type=complex`.
#! * Columns of the input `matrix` must be intercalated (and even in
#!   number) when `pair=1` or `pair=3`.
#! * optional `comment`: one or more strings, or a single list of strings
#!   (such as `lis[4]` returned by `ReadMTXE`), to be written after the
#!   MTX header line.
#!
#! The second line (`% Field: ...`) specifying the field is written
#! automatically **only** when the GAP option `field` is provided. If the
#! `field` option is omitted, the field used to format entries is inferred
#! from `matrix` when possible (defaulting to $\mathop{\rm GF}(2)$), and
#! no `% Field:` line is emitted.
#!
#! See Chapter <Ref Chap="Chapter_FileFormat"/> for the details of how the
#! elements of the field are represented depending on whether the field is
#! a prime field ($q$ a prime) or an extension field with $q=p^m$, $m &gt; 1$.
DeclareGlobalFunction("WriteMTXE");


#! @Section HelperFunctions

#! @Description Calculate the average of the components of a non-empty
#! numerical `vector`.
#! @Arguments vector
#! @Returns floating-point average of the entries of `vector`
DeclareGlobalFunction("QDR_AverageCalc");

#! @Description Calculate the symplectic weight of a `vector` with an even
#! number of entries from the field `field`. The elements of the pairs are
#! intercalated: $(a_1, b_1, a_2, b_2, \ldots)$. Even length and field
#! characteristic compatibility are verified.
#! @Returns symplectic weight of `vector`
#! @Arguments vector, field
DeclareGlobalFunction("QDR_SymplVecWeight");

#! @Description Count the total number of non-zero entries in a finite-field
#! `matrix`. Returns `0` for an empty list `[]`.
#! @Arguments matrix
#! @Returns number of non-zero elements
DeclareGlobalFunction("QDR_WeightMat");

#! @Description Auxiliary function to print out the relevant probabilities
#! given the list `vector` of multiplicities of the codewords found.
#! Additional parameters are `n`, the code length, and `num`, the number of
#! repetitions; these are ignored in the present version of the program.
#! See <Ref Sect="Section_Empirical"/> for related discussion.
#! @Arguments vector, n, num
#! @Returns nothing
DeclareGlobalFunction("QDR_DoProbOut");

#! @Description Parse a string describing a Galois field.
#! Supported formats: `Z(p)`, `GF(q)`, and `GF(q^m)`, where `p` must be a
#! positive prime, `q` a positive prime or prime power, and `m` a positive
#! integer. No spaces are allowed.
#! @Returns the corresponding Galois field
#! @Arguments str
DeclareGlobalFunction("QDR_ParseFieldStr");

#! @Description Parse non-empty string `str` as a polynomial over the field
#! `F`. Only characters in `"0123456789*+-^x"` are allowed in the string.
#! In particular, no spaces are allowed.
#! @Returns the corresponding polynomial
#! @Arguments F, str
DeclareGlobalFunction("QDR_ParsePolyStr");

#! @Description Create a header string describing the finite field `F` for
#! use in the function `WriteMTXE`.
#! If `F` is a prime Galois field, just specify it:
#! @BeginCode FieldHeaderPrime
#! % Field: GF(p)
#! @EndCode
#! @InsertCode FieldHeaderPrime
#! For an extension field $\mathop{\rm GF}(p^m)$ with $p$ prime and $m &gt; 1$,
#! also give the primitive polynomial **which should not contain any
#! spaces**. For example,
#! @BeginCode FieldHeaderExt
#! % Field: GF(7^4) PrimitiveP(x): x^4-2*x^2-3*x+3
#! @EndCode
#! @InsertCode FieldHeaderExt
#! See Chapter <Ref Chap="Chapter_FileFormat"/> for details.
#! @Returns the created header string
#! @Arguments F
DeclareGlobalFunction("QDR_FieldHeaderStr");

#! @Description Process the field header (second line in the MTXE file
#! format), including the field, `PrimitiveP(x):` record, and anything else.
#! Supported format options:
#! @BeginCode FieldHeaderA
#! % Field: field PrimitiveP(x): polynomial Format: format
#! @EndCode
#! @InsertCode FieldHeaderA
#!
#! Here the records should be separated by one or more spaces, while
#! `field`, `polynomial`, and `format` **should not contain any spaces.**
#! Any additional records in this line will be silently ignored.
#!
#! The `field` option should specify a valid field, `Z(p)`, `GF(q)`, or
#! `GF(p^m)`, where $q &gt; 1$ is a power of the prime $p$.
#!
#! The `polynomial` should be a valid expanded monic polynomial with
#! integer coefficients, with a single independent variable `x`; it should
#! contain no spaces. An error will be signaled if `polynomial` is not a
#! valid primitive polynomial of the `field`. This argument is optional;
#! by default, the Conway polynomial will be used.
#!
#! The optional `format` string (**not implemented**) should be
#! `"AdditiveInt"` (the default for prime fields), `"PowerInt"` (the
#! default for extension fields with $m &gt; 1$), or `"VectorInt"`.
#!
#! `AdditiveInt` indicates that values listed are expected to be in the
#! corresponding prime field and should be interpreted as integers mod $p$.
#! `PowerInt` indicates that field elements are represented as integer
#! powers of the primitive element, root of the primitive polynomial, or
#! $-1$ for the zero field element.
#! `VectorInt` corresponds to encoding coefficients of a degree-$(m-1)$
#! $p$-ary polynomial representing field elements into a $p$-ary integer.
#! In this notation, any negative value will be taken mod $p$, thus $-1$
#! will be interpreted as $p-1$, the additive inverse of the field $1$.
#!
#! On input, `recs` should contain a list of tokens obtained by splitting
#! the field record line; `optF` should be assigned to
#! `ValueOption("field")` or `fail`.
#!
#! @Arguments recs, optF
#! @Returns the list `[Field, ConversionDegree, FormatIndex]` (plus
#! anything else we may need in the future); the list is to be used as the
#! second parameter in `QDR_ProcEntry()`
DeclareGlobalFunction("QDR_ProcessFieldHeader");

#! @Description Convert a string entry which should represent an integer to
#! the Galois field element as specified in `fmt`.
#! * `str`: the string representing an integer.
#! * `fmt`: a list `[Field, ConversionDegree, FormatIndex]` where:
#!   - `Field` is the Galois field $\mathop{\rm GF}(p^m)$ of the code;
#!   - `ConversionDegree` $c$: every element $x$ read is replaced with
#!     $x^c$, which may be needed if a non-standard primitive polynomial is
#!     used to define the field;
#!   - `FormatIndex` in `{0, 1, 2}`: `0` indicates no conversion (just a
#!     modular integer); `1` indicates that the integer represents a power
#!     of the primitive element, or $-1$ for 0; `2` indicates that the
#!     integer encodes coordinates of a length-$m$ vector as the digits of
#!     a $p$-ary integer (**not yet implemented**).
#! * `FileName`, `LineNo`: the name and line number of the input file, used
#!   to report errors.
#!
#! @Returns the converted field element
#! @Arguments str, fmt, FileName, LineNo
DeclareGlobalFunction("QDR_ProcEntry");

#! @Arguments matrix, field
#! @Description Given a two-block `matrix` with intercalated columns
#! $(a_1, b_1, a_2, b_2, \ldots)$, calculate the corresponding check matrix
#! `H` with columns $(-b_1, a_1, -b_2, a_2, \ldots)$. Returns `[]` if
#! `matrix` is empty.
#!
#! The parity of the number of columns is verified.
#! @Returns `H` (the check matrix constructed)
DeclareGlobalFunction("QDR_MakeH");

#! @Arguments poly, m, n, field
#! @Returns `m` by `n` circulant matrix constructed from the polynomial
#! coefficients
#! @Description Given the polynomial `poly`
#! $a_0 + b_0 x + a_1 x^2 + b_1 x^3 + \ldots$ with coefficients from
#! `field` (with at most `n` coefficients), constructs the corresponding
#! `m` by `n` double circulant matrix (typically with `n` even, twice the
#! code length) obtained by `m` repeated cyclic shifts of the length-`n`
#! coefficient vector by $s=2$ positions at a time. Returns `[]` if
#! `m = 0`.
DeclareGlobalFunction("QDR_DoCirc");
