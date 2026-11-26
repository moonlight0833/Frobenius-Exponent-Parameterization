TOTAL_START := Cputime();
seed := Random(2^31-1);
SetSeed(seed);
printf "RUN_SEED=%o\n", seed;

function ApplyLin(a, z)
    r := Parent(z)!0;
    t := z;
    for s in [1..#a] do
        r +:= a[s]*t;
        t := t^2;
    end for;
    return r;
end function;

function AddLinV(a, b)
    return [a[i]+b[i] : i in [1..#a]];
end function;

function IdLinV(F, n)
    return [F!1] cat [F!0 : i in [2..n]];
end function;

function ComposeLin(a, b)
    n := #a;
    F := Parent(a[1]);
    c := [F!0 : i in [1..n]];
    bp := [[b[j+1]^(2^i) : i in [0..n-1]] : j in [0..n-1]];
    for i in [0..n-1] do
        ai := a[i+1];
        if ai ne F!0 then
            for j in [0..n-1] do
                c[((i+j) mod n)+1] +:= ai*bp[j+1][i+1];
            end for;
        end if;
    end for;
    return c;
end function;

function TwistLin(a, e)
    n := #a;
    F := Parent(a[1]);
    b := [F!0 : i in [1..n]];
    for j in [0..n-1] do
        b[((j+e) mod n)+1] := a[j+1]^(2^e);
    end for;
    return b;
end function;

function LinToMat(a, w, n)
    imgs := [ApplyLin(a, w^j) : j in [0..n-1]];
    return Matrix(GF(2), n, n,
        [Eltseq(imgs[j+1])[r+1] : r in [0..n-1], j in [0..n-1]]);
end function;

function LinInverse(a, w, n)
    F := Parent(w);
    imgs := [ApplyLin(a, w^j) : j in [0..n-1]];
    D := Matrix(F, n, n, [imgs[j+1]^(2^i) : j in [0..n-1], i in [0..n-1]]);
    rhs := Vector(F, [w^j : j in [0..n-1]]);
    sol := Solution(D, rhs);
    return [sol[i] : i in [1..n]];
end function;

function RandomDenseInvLin(w, n)
    F := Parent(w);
    while true do
        a := [Random(F) : i in [1..n]];
        if &and[v ne F!0 : v in a] and Rank(LinToMat(a, w, n)) eq n then
            b := LinInverse(a, w, n);
            if &and[v ne F!0 : v in b] then
                return a, b;
            end if;
        end if;
    end while;
end function;

function Hw(a)
    return &+Intseq(a, 2);
end function;

function PrimitiveCost(n, d)
    return (1-1/(2.7*d))*n-Log(n*1.0)/Log(2.0);
end function;

function OptimizePylon(n, e, label)
    best := 10^9;
    hopt := 0;
    sopt := 0;
    tested := 0;
    skipped := 0;
    for h in [1..n-1] do
        if Gcd(h, n) ne 1 then
            skipped +:= 1;
            continue;
        end if;
        tested +:= 1;
        s := (h*e) mod n;
        d := 2*Max(h, s);
        if d lt best or (d eq best and h lt hopt) then
            best := d;
            hopt := h;
            sopt := s;
        end if;
    end for;
    printf "PYLON_SEARCH_SUMMARY label=%o tested=%o skipped=%o h_opt=%o s_opt=%o d_opt=%o\n",
        label, tested, skipped, hopt, sopt, best;
    return hopt, sopt, best;
end function;

procedure CheckPylonRefined(n, e, h, label)
    M := 2^n-1;
    A := &+[2^((j*e) mod n) : j in [0..h-1]];
    s := (h*e) mod n;
    Kexp := 2^s-1;
    direct := 2*Max(h, s);
    exponents := Seqset([(A*(2^j)) mod M : j in [0..n-1]] cat
        [(Kexp*(2^j)) mod M : j in [0..n-1]]);
    maxWeight := -1;
    argA := -1;
    argB := -1;
    pairCount := 0;
    for a in exponents do
        for b in exponents do
            pairCount +:= 1;
            combined := (a+b) mod M;
            weight := Hw(combined);
            if weight gt maxWeight then
                maxWeight := weight;
                argA := a;
                argB := b;
            end if;
        end for;
    end for;
    refined := Min(direct, maxWeight);
    assert refined eq direct;
    printf "PYLON_REFINED_SUMMARY label=%o h=%o s=%o distinct_exponents=%o pair_count=%o max_product_weight=%o argmax_A=%o argmax_B=%o direct=%o refined=%o refinement_gain=%o: PASS\n",
        label, h, s, #exponents, pairCount, maxWeight, argA, argB, direct, refined, direct-refined;
end procedure;

printf "=== PART 1A: exhaustive structured searches for all real Pylon modelings ===\n";
RealPylonCases := [
    <"Pylon-128", "S1", 137, 70, 2, 3, 6, 121.45>,
    <"Pylon-128", "S2", 137, 75, 11, 3, 22, 127.60>,
    <"Pylon-192", "S1", 197, 94, 19, 13, 38, 187.46>,
    <"Pylon-192", "S2", 197, 105, 2, 13, 26, 186.57>,
    <"Pylon-256", "S1", 263, 129, 37, 39, 78, 253.71>,
    <"Pylon-256", "S2", 263, 136, 2, 9, 18, 249.55>,
    <"Pylon-512", "S1", 521, 248, 19, 23, 46, 507.78>,
    <"Pylon-512", "S2", 521, 273, 21, 2, 42, 507.38>
];
for c in RealPylonCases do
    name, modeling, nn, ee, he, se, de, costExpected := Explode(c);
    label := name cat "-" cat modeling;
    hh, ss, dd := OptimizePylon(nn, ee, label);
    CheckPylonRefined(nn, ee, hh, label);
    cost := PrimitiveCost(nn, dd);
    assert hh eq he and ss eq se and dd eq de;
    assert Abs(cost-costExpected) lt 0.0051;
    printf "PYLON_OPT label=%o h=%o s=%o d=%o Cprim=%.2o expected=%.2o: PASS\n",
        label, hh, ss, dd, cost, costExpected;
end for;

printf "\n=== PART 1B: Pylon parameterization and field-level recovery ===\n";
n := 13;
e1 := 8;
e2 := 10;
P2<X> := PolynomialRing(GF(2));
fpoly := IrreduciblePolynomial(GF(2), n);
F<w> := ext<GF(2) | fpoly>;
Mord := 2^n-1;
aM1, aM1i := RandomDenseInvLin(w, n);
aM2, aM2i := RandomDenseInvLin(w, n);
aM3, aM3i := RandomDenseInvLin(w, n);
g1 := Random(F);
g2 := Random(F);
iv := Random(F);
pt := Random(F);
ebar1 := Modinv(2^e1-1, Mord);
ebar2 := Modinv(2^e2-1, Mord);

function PylonForward(p)
    z1 := ApplyLin(aM1, p)+g1;
    x1 := z1^ebar1;
    z2 := ApplyLin(aM2, x1+p)+iv;
    x2 := z2^ebar2;
    return ApplyLin(aM3, x2)+z2+p+g2;
end function;

z1t := ApplyLin(aM1, pt)+g1;
x1t := z1t^ebar1;
z2t := ApplyLin(aM2, x1t+pt)+iv;
x2t := z2t^ebar2;
ct := ApplyLin(aM3, x2t)+z2t+pt+g2;
assert PylonForward(pt) eq ct;
assert x1t^(2^e1) eq z1t*x1t;
assert x2t^(2^e2) eq z2t*x2t;

aM2I := AddLinV(aM2, IdLinV(F, n));
L1 := ComposeLin(aM3i, aM2);
L2 := ComposeLin(ComposeLin(aM3i, aM2I), aM1i);
L3 := aM2;
L4 := ComposeLin(aM2, aM1i);
c1 := ApplyLin(aM3i, ct+iv+g2+ApplyLin(aM2I, ApplyLin(aM1i, g1)));
c2 := iv+ApplyLin(aM2, ApplyLin(aM1i, g1));
L5 := TwistLin(L1, e2);
L6 := TwistLin(L2, e2);
c3 := c1^(2^e2);
kstar := z1t;
Atrue := ApplyLin(L1, x1t)+ApplyLin(L2, kstar)+c1;
Btrue := ApplyLin(L3, x1t)+ApplyLin(L4, kstar)+c2;
Rtrue := ApplyLin(L5, x1t)+ApplyLin(L6, kstar)+c3;
assert Atrue eq x2t;
assert Btrue eq z2t;
assert Atrue*Btrue eq Rtrue;
assert Rtrue eq Atrue^(2^e2);

h, sPar, dBound := OptimizePylon(n, e1, "reduced-Pylon-S1");
CheckPylonRefined(n, e1, h, "reduced-Pylon-S1");
Aexp := &+[2^((j*e1) mod n) : j in [0..h-1]];
Kexp := 2^sPar-1;
Ainv := Modinv(Aexp, Mord);
assert ((2^e1-1)*Aexp) mod Mord eq 2^sPar-1;
assert Gcd(Aexp, Mord) eq 1;
assert Gcd(Kexp, Mord) eq 1;
assert &+Intseq(Aexp, 2) eq h;
assert &+Intseq(Kexp, 2) eq sPar;
assert h eq 2 and sPar eq 3 and dBound eq 6;

function FhEval(t)
    x := t^Aexp;
    k := t^Kexp;
    return (ApplyLin(L1,x)+ApplyLin(L2,k)+c1)*(ApplyLin(L3,x)+ApplyLin(L4,k)+c2)
        + ApplyLin(L5,x)+ApplyLin(L6,k)+c3;
end function;

tStar := x1t^Ainv;
assert FhEval(tStar) eq F!0;
assert tStar^Aexp eq x1t;
assert tStar^Kexp eq kstar;
printf "n=%o e1=%o e2=%o seed=%o modulus=%o\n", n, e1, e2, seed, fpoly;
printf "h=%o s=%o d_h=%o; parameterization and planted-root checks: PASS\n", h, sPar, dBound;

termsA := [<(Aexp*(2^j)) mod Mord, L1[j+1]> : j in [0..n-1]]
    cat [<(Kexp*(2^j)) mod Mord, L2[j+1]> : j in [0..n-1]] cat [<0,c1>];
termsB := [<(Aexp*(2^j)) mod Mord, L3[j+1]> : j in [0..n-1]]
    cat [<(Kexp*(2^j)) mod Mord, L4[j+1]> : j in [0..n-1]] cat [<0,c2>];
termsR := [<(Aexp*(2^j)) mod Mord, L5[j+1]> : j in [0..n-1]]
    cat [<(Kexp*(2^j)) mod Mord, L6[j+1]> : j in [0..n-1]] cat [<0,c3>];
V := [F!0 : i in [1..Mord]];
for ta in termsA do
    for tb in termsB do
        V[((ta[1]+tb[1]) mod Mord)+1] +:= ta[2]*tb[2];
    end for;
end for;
for tr in termsR do
    V[tr[1]+1] +:= tr[2];
end for;
Pp<T> := PolynomialRing(F);
G := Pp!V;
for i in [1..10] do
    tt := Random(F);
    assert Evaluate(G, tt) eq FhEval(tt);
end for;
ROOT_START := Cputime();
Rts := Roots(G);
ROOT_TIME := Cputime()-ROOT_START;
distinct := [r[1] : r in Rts];
nzRoots := [r : r in distinct | r ne F!0];
nValid := 0;
nSpurA0 := 0;
nOther := 0;
nHits := 0;
for ri in [1..#Rts] do
    rt := Rts[ri][1];
    multiplicity := Rts[ri][2];
    if rt eq F!0 then
        printf "PYLON_ROOT_CHECK index=%o multiplicity=%o root=0 SKIP_zero_parameter\n", ri, multiplicity;
        continue;
    end if;
    xr := rt^Aexp;
    kr := rt^Kexp;
    Aval := ApplyLin(L1,xr)+ApplyLin(L2,kr)+c1;
    ptRec := ApplyLin(aM1i, kr+g1);
    forwardOK := PylonForward(ptRec) eq ct;
    planted := ptRec eq pt;
    if forwardOK then
        nValid +:= 1;
        if planted then nHits +:= 1; end if;
        status := "VALID";
    elif Aval eq F!0 then
        nSpurA0 +:= 1;
        status := "REJECT_x2_zero";
    else
        nOther +:= 1;
        status := "REJECT_other";
    end if;
    printf "PYLON_ROOT_CHECK index=%o multiplicity=%o root=%o forward_valid=%o planted=%o status=%o\n",
        ri, multiplicity, rt, forwardOK, planted, status;
end for;
assert nHits eq 1;
assert tStar in nzRoots;
assert nOther eq 0;
printf "field polynomial degree=%o; distinct roots=%o; nonzero roots=%o\n", Degree(G), #distinct, #nzRoots;
printf "genuine preimages=%o; x2=0 spurious=%o; other spurious=%o; planted preimage recovered=true\n", nValid, nSpurA0, nOther;
printf "root finding time=%.3o s; PART 1: PASS\n", ROOT_TIME;

printf "\n=== PART 2: exact Boolean degrees for the same Pylon instance ===\n";
DEG_START := Cputime();
N2 := 2^n;
TT := [[[GF(2)!0 : i in [1..N2]] : r in [1..n]] : f in [1..5]];
for i in [0..N2-1] do
    t := F!Intseq(i, 2, n);
    x := t^Aexp;
    k := t^Kexp;
    Aval := ApplyLin(L1,x)+ApplyLin(L2,k)+c1;
    Bval := ApplyLin(L3,x)+ApplyLin(L4,k)+c2;
    Fval := Aval*Bval+ApplyLin(L5,x)+ApplyLin(L6,k)+c3;
    vals := [x, k, Aval, Bval, Fval];
    for f in [1..5] do
        dv := Eltseq(vals[f]);
        for r in [1..n] do
            TT[f][r][i+1] := GF(2)!dv[r];
        end for;
    end for;
end for;
pc := [&+Intseq(i, 2) : i in [0..N2-1]];
function ANFDegree(a)
    for lev in [0..n-1] do
        step := 2^lev;
        b := 0;
        while b lt N2 do
            for j in [b..b+step-1] do
                a[j+step+1] +:= a[j+1];
            end for;
            b +:= 2*step;
        end while;
    end for;
    support := [pc[i+1] : i in [0..N2-1] | a[i+1] ne GF(2)!0];
    return #support eq 0 select -1 else Max(support);
end function;
names := ["x(t)", "k(t)", "A(t)", "B(t)", "F_h(t)"];
bounds := [h, sPar, Max(h,sPar), Max(h,sPar), dBound];
allOK := true;
allTight := true;
for f in [1..5] do
    degs := [ANFDegree(TT[f][r]) : r in [1..n]];
    mx := Max(degs);
    mn := Min(degs);
    allOK := allOK and mx le bounds[f];
    allTight := allTight and mn eq bounds[f];
    printf "%o: coordinate degrees=%o; bound=%o\n", names[f], degs, bounds[f];
end for;
assert allOK;
printf "all coordinate bounds hold=%o; every coordinate attains its bound=%o\n", allOK, allTight;
printf "PART 2 time=%.3o s; PART 2: PASS\n", Cputime()-DEG_START;

printf "\n=== PART 3: AIM multi-branch parameterization and recovery ===\n";
function OptimizeMultiBranch(n, exps, label)
    M := 2^n-1;
    best := 10^9;
    bestDirect := 10^9;
    eopt := 0;
    hopt := 0;
    degOpt := [];
    Aopt := 0;
    tested := 0;
    skipped := 0;
    for e in exps do
        if Gcd(e, n) ne 1 then
            skipped +:= n-1;
            continue;
        end if;
        for h in [1..n-1] do
            if Gcd(h, n) ne 1 then
                skipped +:= 1;
                continue;
            end if;
            A := &+[2^((j*e) mod n) : j in [0..h-1]];
            if Gcd(A, M) ne 1 then
                skipped +:= 1;
                continue;
            end if;
            tested +:= 1;
            degs := [Hw(((2^ei-1)*A) mod M) : ei in exps];
            direct := h+Max(degs);
            bestDirect := Min(bestDirect, direct);
            s := (h*e) mod n;
            Kexp := 2^s-1;
            mixed := [];
            for ei in exps do
                branchExponent := ((2^ei-1)*A) mod M;
                mixedBound := Max([Hw((Kexp+(2^j)*branchExponent) mod M) : j in [0..n-1]]);
                Append(~mixed, mixedBound);
            end for;
            d := Min(direct, Max([h] cat degs cat mixed));
            if d lt best or (d eq best and (e gt eopt or (e eq eopt and h lt hopt))) then
                best := d;
                eopt := e;
                hopt := h;
                degOpt := degs;
                Aopt := A;
            end if;
        end for;
    end for;
    assert best eq bestDirect;
    printf "AIM_SEARCH_SUMMARY label=%o tested=%o skipped=%o e_opt=%o h_opt=%o direct_opt=%o refined_opt=%o refinement_gain=%o branch_degrees=%o\n",
        label, tested, skipped, eopt, hopt, bestDirect, best, bestDirect-best, degOpt;
    return eopt, hopt, best, degOpt, Aopt;
end function;

function ComputeAIM2Candidate(n, exps, s)
    M := 2^n-1;
    Kexp := 2^s-1;
    assert Gcd(Kexp, M) eq 1;
    hs := [];
    As := [];
    mixed := [];
    argmaxJs := [];
    argmaxExponents := [];
    for bi in [1..#exps] do
        ei := exps[bi];
        assert Gcd(ei, n) eq 1;
        hi := (s*Modinv(ei, n)) mod n;
        Ai := &+[2^((j*ei) mod n) : j in [0..hi-1]];
        assert ((2^ei-1)*Ai) mod M eq Kexp;
        assert Gcd(Ai, M) eq 1;
        assert Hw(Ai) eq hi;
        maxMixed := -1;
        argj := -1;
        argExponent := -1;
        for j in [0..n-1] do
            exponent := (Kexp+(2^j)*Ai) mod M;
            weight := Hw(exponent);
            if weight gt maxMixed then
                maxMixed := weight;
                argj := j;
                argExponent := exponent;
            end if;
        end for;
        Append(~hs, hi);
        Append(~As, Ai);
        Append(~mixed, maxMixed);
        Append(~argmaxJs, argj);
        Append(~argmaxExponents, argExponent);
    end for;
    direct := s+Max(hs);
    refined := Min(direct, Max([s] cat hs cat mixed));
    return hs, As, mixed, direct, refined, argmaxJs, argmaxExponents;
end function;

function OptimizeAIM2(n, exps, label)
    best := 10^9;
    sopt := 0;
    directOpt := 0;
    hsOpt := [];
    AsOpt := [];
    mixedOpt := [];
    tested := 0;
    skipped := 0;
    for s in [1..n-1] do
        if Gcd(s, n) ne 1 then
            skipped +:= 1;
            continue;
        end if;
        tested +:= 1;
        hs, As, mixed, direct, refined, argmaxJs, argmaxExponents := ComputeAIM2Candidate(n, exps, s);
        if refined lt best or (refined eq best and s lt sopt) then
            best := refined;
            sopt := s;
            directOpt := direct;
            hsOpt := hs;
            AsOpt := As;
            mixedOpt := mixed;
        end if;
    end for;
    printf "AIM2_SEARCH_SUMMARY label=%o tested=%o skipped=%o s_opt=%o branch_degrees=%o mixed_bounds=%o direct_opt=%o refined_opt=%o\n",
        label, tested, skipped, sopt, hsOpt, mixedOpt, directOpt, best;
    return sopt, best, hsOpt, mixedOpt, AsOpt, directOpt;
end function;

RealCases := [
    <"AIM-I",128,[3,27],5,27,5,20,[15,7],118.63>,
    <"AIM-III",192,[5,29],7,29,1,30,[5,29],182.04>,
    <"AIM-V",256,[3,53,7],5,53,5,40,[15,9,35],245.63>
];
for c in RealCases do
    name, nn, exps, eo, he, hh, dd, expectedDegrees, costExpected := Explode(c);
    ee, hopt, dopt, degs, AA := OptimizeMultiBranch(nn, exps, name);
    assert ee eq he and hopt eq hh and dopt eq dd and degs eq expectedDegrees;
    MM := 2^nn-1;
    assert Gcd(AA, MM) eq 1;
    assert Hw(AA) eq hopt;
    branchExponent := ((2^ee-1)*AA) mod MM;
    assert Hw(branchExponent) eq expectedDegrees[Index(exps, ee)];
    cost := PrimitiveCost(nn, dopt);
    assert Abs(cost-costExpected) lt 0.0051;
    printf "AIM_OPT %o: e=%o h=%o d=%o branch_degrees=%o Cprim=%.2o expected=%.2o; integer_and_gcd_checks=PASS\n",
        name, ee, hopt, dopt, degs, cost, costExpected;
end for;

nA := 8;
eOut := 5;
branchE := [2,3];
fA := IrreduciblePolynomial(GF(2), nA);
FA<z> := ext<GF(2) | fA>;
aB1, aB1i := RandomDenseInvLin(z, nA);
aB2, aB2i := RandomDenseInvLin(z, nA);
layersA := [aB1, aB2];
eA, hA, dA, boundDegrees, AA := OptimizeMultiBranch(nA, branchE, "reduced-AIM");
assert eA eq 3 and hA eq 1 and dA eq 4 and boundDegrees eq [2,3];
MA := 2^nA-1;
AAinv := Modinv(AA, MA);
function AIMForward(k)
    v := FA!0;
    for i in [1..#branchE] do
        v +:= ApplyLin(layersA[i], k^(2^branchE[i]-1));
    end for;
    return v^(2^eOut-1)+k;
end function;
function ApplyLinPoly(a, P)
    R := Parent(P)!0;
    for j in [0..#a-1] do
        R +:= a[j+1]*(P^(2^j));
    end for;
    return R;
end function;
kA := Random(FA);
yA := AIMForward(kA);
tA := kA^AAinv;
assert tA^AA eq kA;
PA<U> := PolynomialRing(FA);
Kpoly := (PA.1)^AA;
Vpoly := PA!0;
for i in [1..#branchE] do
    Vpoly +:= ApplyLinPoly(layersA[i], Kpoly^(2^branchE[i]-1));
end for;
GA := (Kpoly+yA)*Vpoly+Vpoly^(2^eOut);
assert Evaluate(GA, tA) eq FA!0;

N2A := 2^nA;
pcA := [&+Intseq(i, 2) : i in [0..N2A-1]];
function ANFDegreeAIM(a)
    for lev in [0..nA-1] do
        step := 2^lev;
        b := 0;
        while b lt N2A do
            for j in [b..b+step-1] do
                a[j+step+1] +:= a[j+1];
            end for;
            b +:= 2*step;
        end while;
    end for;
    supportA := [pcA[i+1] : i in [0..N2A-1] | a[i+1] ne GF(2)!0];
    return #supportA eq 0 select -1 else Max(supportA);
end function;
TTA := [[GF(2)!0 : i in [1..N2A]] : r in [1..nA]];
for i in [0..N2A-1] do
    val := Evaluate(GA, FA!Intseq(i, 2, nA));
    dv := Eltseq(val);
    for r in [1..nA] do
        TTA[r][i+1] := GF(2)!dv[r];
    end for;
end for;
degsA := [ANFDegreeAIM(TTA[r]) : r in [1..nA]];
maxDegA := Max(degsA);
assert maxDegA le dA;
printf "reduced AIM exact ANF degrees=%o; maximum=%o; optimized bound=%o\n", degsA, maxDegA, dA;

RtsA := Roots(GA);
validA := 0;
hitA := false;
zeroRootA := false;
for ri in [1..#RtsA] do
    rt := RtsA[ri][1];
    multiplicity := RtsA[ri][2];
    kr := Evaluate(Kpoly, rt);
    forwardOK := AIMForward(kr) eq yA;
    planted := kr eq kA;
    if forwardOK then
        validA +:= 1;
        if planted then hitA := true; end if;
    end if;
    if rt eq FA!0 then zeroRootA := true; end if;
    printf "AIM_ROOT_CHECK index=%o multiplicity=%o root=%o recovered_key=%o forward_valid=%o planted=%o zero_parameter=%o\n",
        ri, multiplicity, rt, kr, forwardOK, planted, rt eq FA!0;
end for;
assert hitA;
assert validA ge 1;
printf "reduced AIM: n=%o exponents=(2,3,5), e=%o h=%o d=%o branch degrees=%o, polynomial degree=%o\n", nA, eA, hA, dA, boundDegrees, Degree(GA);
printf "roots=%o; forward-valid candidates=%o; filtered candidates=%o; planted key recovered=true; t=0 root=%o\n", #RtsA, validA, #RtsA-validA, zeroRootA;
printf "PART 3: PASS\n";

printf "\n=== PART 4A: exhaustive refined-degree searches for real AIM2 variants ===\n";
RealAIM2Cases := [
    <"AIM2-I",128,[49,91],5,36,[21,31],[26,36],119.68>,
    <"AIM2-III",192,[17,47],7,48,[23,41],[30,48],182.93>,
    <"AIM2-V",256,[11,141,7],49,59,[51,53,7],[58,59,56],246.39>
];
for c in RealAIM2Cases do
    name, nn, exps, se, de, expectedH, expectedMixed, costExpected := Explode(c);
    ss, dd, hs, mixed, As, direct := OptimizeAIM2(nn, exps, name);
    assert ss eq se and dd eq de and hs eq expectedH and mixed eq expectedMixed;
    if name eq "AIM2-V" then
        assert direct eq 102 and dd eq 59;
        printf "AIM2_V_REFINEMENT direct_bound=%o refined_bound=%o reduction=%o: PASS\n", direct, dd, direct-dd;
    end if;
    cost := PrimitiveCost(nn, dd);
    assert Abs(cost-costExpected) lt 0.0051;
    printf "AIM2_OPT %o: s=%o branch_degrees=%o mixed_bounds=%o direct=%o refined=%o Cprim=%.2o expected=%.2o: PASS\n",
        name, ss, hs, mixed, direct, dd, cost, costExpected;
end for;

printf "\n=== PART 4B: reduced AIM2 parameterization, exact ANF degrees, and recovery ===\n";
nB := 8;
branchEB := [3,5];
eOutB := 7;
sB, dB, branchDegreesB, mixedBoundsB, AB, directB := OptimizeAIM2(nB, branchEB, "reduced-AIM2");
assert sB eq 1 and dB eq 6 and branchDegreesB eq [3,5] and mixedBoundsB eq [4,6];
MB := 2^nB-1;
KBexp := 2^sB-1;
DB := [Modinv(2^e-1, MB) : e in branchEB];
fB := IrreduciblePolynomial(GF(2), nB);
FB<zB> := ext<GF(2) | fB>;
aC1, aC1i := RandomDenseInvLin(zB, nB);
aC2, aC2i := RandomDenseInvLin(zB, nB);
layersB := [aC1,aC2];
rB := Random(FB);
kB := Random(FB);
while kB eq FB!0 do
    kB := Random(FB);
end while;

function AIM2ForwardB(k)
    v := rB;
    for i in [1..#branchEB] do
        v +:= ApplyLin(layersB[i], k^DB[i]);
    end for;
    return v^(2^eOutB-1)+k;
end function;

xBtrue := [kB^DB[i] : i in [1..#branchEB]];
yB := AIM2ForwardB(kB);
tB := kB^Modinv(KBexp, MB);
assert tB^KBexp eq kB;
for i in [1..#branchEB] do
    assert tB^AB[i] eq xBtrue[i];
    assert xBtrue[i]^(2^branchEB[i]-1) eq kB;
    assert ((2^branchEB[i]-1)*AB[i]) mod MB eq KBexp;
    assert Gcd(AB[i], MB) eq 1;
end for;

PB<U2> := PolynomialRing(FB);
KBpoly := (PB.1)^KBexp;
VBpoly := PB!rB;
for i in [1..#branchEB] do
    VBpoly +:= ApplyLinPoly(layersB[i], (PB.1)^AB[i]);
end for;
GB := (KBpoly+yB)*VBpoly+VBpoly^(2^eOutB);
assert Evaluate(GB, tB) eq FB!0;
printf "reduced AIM2: n=%o input_exponents=%o output_exponent=%o s=%o direct=%o refined=%o branch_degrees=%o mixed_bounds=%o\n",
    nB, branchEB, eOutB, sB, directB, dB, branchDegreesB, mixedBoundsB;
printf "reduced AIM2 modulus=%o; joint parameterization and planted-root checks: PASS\n", fB;

DEG_START_B := Cputime();
N2B := 2^nB;
pcB := [&+Intseq(i, 2) : i in [0..N2B-1]];
function ANFDegreeAIM2(a)
    for lev in [0..nB-1] do
        step := 2^lev;
        b := 0;
        while b lt N2B do
            for j in [b..b+step-1] do
                a[j+step+1] +:= a[j+1];
            end for;
            b +:= 2*step;
        end while;
    end for;
    supportB := [pcB[i+1] : i in [0..N2B-1] | a[i+1] ne GF(2)!0];
    return #supportB eq 0 select -1 else Max(supportB);
end function;
TTB := [[GF(2)!0 : i in [1..N2B]] : r in [1..nB]];
for i in [0..N2B-1] do
    val := Evaluate(GB, FB!Intseq(i, 2, nB));
    dv := Eltseq(val);
    for r in [1..nB] do
        TTB[r][i+1] := GF(2)!dv[r];
    end for;
end for;
degsB := [ANFDegreeAIM2(TTB[r]) : r in [1..nB]];
maxDegB := Max(degsB);
assert maxDegB le dB;
printf "reduced AIM2 exact ANF degrees=%o; maximum=%o; optimized_bound=%o; direct_bound=%o\n",
    degsB, maxDegB, dB, directB;
printf "PART 4B ANF time=%.3o s\n", Cputime()-DEG_START_B;

ROOT_START_B := Cputime();
RtsB := Roots(GB);
validB := 0;
hitB := false;
zeroRootB := false;
for ri in [1..#RtsB] do
    rt := RtsB[ri][1];
    multiplicity := RtsB[ri][2];
    kr := Evaluate(KBpoly, rt);
    branchValues := [rt^AB[i] : i in [1..#branchEB]];
    forwardOK := AIM2ForwardB(kr) eq yB;
    planted := kr eq kB;
    if forwardOK then
        validB +:= 1;
        if planted then hitB := true; end if;
    end if;
    if rt eq FB!0 then zeroRootB := true; end if;
    printf "AIM2_ROOT_CHECK index=%o multiplicity=%o root=%o recovered_key=%o branch_values=%o forward_valid=%o planted=%o zero_parameter=%o\n",
        ri, multiplicity, rt, kr, branchValues, forwardOK, planted, rt eq FB!0;
end for;
assert hitB;
assert validB ge 1;
assert tB in [r[1] : r in RtsB];
printf "reduced AIM2 polynomial degree=%o; roots=%o; forward_valid=%o; filtered=%o; planted_key_recovered=true; zero_root=%o\n",
    Degree(GB), #RtsB, validB, #RtsB-validB, zeroRootB;
printf "root finding time=%.3o s; PART 4B: PASS\n", Cputime()-ROOT_START_B;
printf "PART 4: PASS\n";
printf "\nALL VERIFICATIONS PASSED; total CPU time=%.3o s\n", Cputime()-TOTAL_START;
quit;
