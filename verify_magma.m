// Standalone Magma verification script for Release 122 (GF(4) [n, 10, d]_4 codes)
// Run: magma verify_magma.m
F<w> := GF(4);
dec := [F!0, F!1, w, w + 1];

procedure CheckCode(fname, n, exp_d, exp_Ad)
    lines := Split(Read(fname), "
");
    entries := [];
    for r in [1..10] do
        toks := Split(lines[r], " ");
        for c in [1..n] do
            Append(~entries, dec[StringToInteger(toks[c]) + 1]);
        end for;
    end for;
    G := Matrix(F, 10, n, entries);
    C := LinearCode(G);
    assert Dimension(C) eq 10;
    d := MinimumWeight(C);
    assert d eq exp_d;
    Ad := NumberOfWords(C, d);
    assert Ad eq exp_Ad;
    printf "[MAGMA PASS] [%o, 10, %o]_4 verified (A_%o = %o)!\n", n, d, d, Ad;
end procedure;

CheckCode("codes/gf4_n205_k10_d136_parent_G.txt", 205, 136, 2706);
CheckCode("codes/gf4_n210_k10_d139_G.txt",        210, 139, 1140);
CheckCode("codes/gf4_n211_k10_d140_G.txt",        211, 140, 2352);
quit;
