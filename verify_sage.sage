# Standalone SageMath verification script for Release 122 (GF(4) [n, 10, d]_4 codes)
# Run: sage verify_sage.sage
import json
F.<w> = GF(4, modulus=x^2 + x + 1)
dec = [F(0), F(1), w, w + 1]

for slug, exp_n, exp_d in [
    ("gf4_n205_k10_d136_parent", 205, 136),
    ("gf4_n210_k10_d139", 210, 139),
    ("gf4_n211_k10_d140", 211, 140),
]:
    data = json.load(open(f"codes/{slug}.json"))
    G = matrix(F, [[dec[v] for v in row] for row in data["G"]])
    C = LinearCode(G)
    assert C.length() == exp_n and C.dimension() == 10
    d = C.minimum_distance()
    assert d == exp_d, f"{slug}: expected d={exp_d}, got {d}"
    print(f"[SAGE PASS] [{exp_n}, 10, {d}]_4 verified!")
