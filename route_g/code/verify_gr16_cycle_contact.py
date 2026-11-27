#!/usr/bin/env python3
"""Two six-event cycles in a reversible, static, elastic two-lead encounter."""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
import json
from pathlib import Path

import numpy as np
from scipy import sparse


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "output/gr16_cycle_contact"


def canonical(word):
    return min(word[j:] + word[:j] for j in range(len(word)))


def ring_energy(word, wall_cost, triple_cost):
    n = len(word)
    walls = sum(word[j] != word[(j+1) % n] for j in range(n))
    triples = sum(word[j] == word[(j+1) % n] == word[(j+2) % n] for j in range(n))
    return walls*wall_cost + triples*triple_cost


def mask(a, b, i, j):
    return tuple(int(a[(i+x) % len(a)])*int(b[(j+x) % len(b)]) for x in range(len(a)))


def transmission_denominator(bits):
    """Coefficients in h=g/t of D=4/T. Exact polynomial transfer at k=pi/2."""
    one = np.zeros(len(bits)+1, dtype=np.int64)
    one[0] = 1
    zero = np.zeros_like(one)
    a, b, c, d = one, zero, zero, one
    for bit in bits:
        # The degree before each multiplication is at most len(bits)-1.
        a, b, c, d = bit*np.roll(a, 1)-c, bit*np.roll(b, 1)-d, a, b
    tr, skew = a+d, b-c
    return tuple(map(int, np.trim_zeros(np.convolve(tr, tr)+np.convolve(skew, skew), "b")))


def inverse_series(den, order):
    """Taylor coefficients of 4/D at g/t = 0 using rational arithmetic."""
    series = [Fraction(4, den[0])]
    for j in range(1, order+1):
        terms = (den[l]*series[j-l] for l in range(1, min(j+1, len(den))))
        series.append(-sum(terms, Fraction(0))/den[0])
    return series


def lead_scattering(bits, h, k):
    """Solve all six discrete Schrodinger equations for both incoming waves.

    Lead phases refer to the nearest contact endpoint on each side. Its
    outgoing amplitude is the endpoint wave function minus the incoming one.
    """
    n = len(bits)
    z = np.exp(1j*k)
    diagonal = (-2*np.cos(k) - h*np.asarray(bits)).astype(complex)
    diagonal[[0, -1]] += z
    lhs = np.diag(diagonal) + np.diag(np.ones(n-1), 1) + np.diag(np.ones(n-1), -1)
    drive = np.zeros((n, 2), complex)
    drive[0, 0] = drive[-1, 1] = z-1/z
    wave = np.linalg.solve(lhs, drive)
    return wave[[0, -1]] - np.eye(2)


def cursor_residual(a, b, h):
    """Direct Hamiltonian identity including both boundary links and all 36 origins."""
    n = len(a)
    coords = list(range(-1, n+1))
    shift = np.roll(np.eye(n), 1, axis=0)
    pair_shift = np.kron(shift, shift)
    gauge = sparse.block_diag([np.linalg.matrix_power(pair_shift, min(n, max(0,x)))
                               for x in coords], format="csr")
    count = n*n
    size = count*len(coords)
    mounted = sparse.lil_matrix((size,size))
    scalar = sparse.lil_matrix((size,size))
    origins = list(product(range(n), repeat=2))
    for k, x in enumerate(coords):
        seg = slice(k*count, (k+1)*count)
        local = [(int(a[i])*int(b[j]) if 0<=x<n else 0) for i,j in origins]
        moved = [(int(a[(i+x)%n])*int(b[(j+x)%n]) if 0<=x<n else 0) for i,j in origins]
        mounted[seg, seg] = np.diag(2+h*np.array(local))
        scalar[seg, seg] = np.diag(2+h*np.array(moved))
        if k+1 < len(coords):
            nxt = slice((k+1)*count,(k+2)*count)
            hop = pair_shift if 0<=x<n else np.eye(count)
            mounted[nxt, seg], mounted[seg, nxt] = -hop, -hop.T
            scalar[nxt, seg], scalar[seg, nxt] = -np.eye(count), -np.eye(count)
    delta = (gauge.T@mounted.tocsr()@gauge - scalar.tocsr()).tocsr()
    return float(np.max(np.abs(delta.data), initial=0.))


def check_contact(a, b, coupling, k, checks, label):
    n = len(a)
    records = []
    hist, grouped, polynomials = Counter(), defaultdict(Counter), Counter()
    series = [Fraction(0)]*5
    worst = dict(transmission=0., reflection=0., unitarity=0., reciprocity=0., mirror=0.)
    for ia, ib in product(range(n), repeat=2):
        bits = mask(a, b, ia, ib)
        den = transmission_denominator(bits)
        trans = Fraction(4, sum(v*coupling**j for j,v in enumerate(den)))
        hist[trans] += 1
        grouped[sum(bits)][trans] += 1
        polynomials[den] += 1
        series = [v+e/(n*n) for v,e in zip(series, inverse_series(den, 4))]
        scatter = lead_scattering(bits, coupling, k)
        mirrored = lead_scattering(bits[::-1], coupling, k)
        errors = dict(transmission=abs(abs(scatter[1,0])**2-float(trans)),
                      reflection=abs(abs(scatter[0,0])**2-float(1-trans)),
                      unitarity=np.max(np.abs(scatter.conj().T@scatter-np.eye(2))),
                      reciprocity=abs(scatter[1,0]-scatter[0,1]),
                      mirror=np.max(np.abs(mirrored-scatter[::-1,::-1])))
        for name, value in errors.items():
            worst[name] = max(worst[name], float(value))
        records.append(dict(origins=[ia, ib], overlap="".join(map(str,bits)),
                            transmission=str(trans), reflection=str(1-trans)))
    for name, error in worst.items():
        checks[label+"_"+name] = error < 2e-12
    checks[label+"_dressed_288_state_hamiltonian"] = cursor_residual(a, b, coupling) < 2e-12
    encode_hist = lambda counts: {str(q): multiplicity for q,multiplicity in sorted(counts.items())}
    mean = sum(q*m for q,m in hist.items())/n**2
    return dict(T=str(mean), R=str(1-mean), histogram=encode_hist(hist),
                histograms_by_overlap_count={str(m): encode_hist(v) for m,v in sorted(grouped.items())},
                denominator_polynomials=[dict(coefficients=list(den),multiplicity=m)
                                         for den,m in sorted(polynomials.items())],
                expansion=[str(v) for v in series], max_boundary_solver_errors=worst, origins=records)


def main():
    card = json.loads((ROOT/"data/CYCLE_CONTACT_CARD.json").read_text())
    a,b = card["cycle_A"],card["cycle_B_same"]
    reverse = card["cycle_B_reversed"]
    h = card["contact_g_over_t"]
    k = np.pi*card["wave_number_times_spacing_over_pi"]
    n = card["cycle_size"]
    J,delta = card["ring_J_over_t"],card["ring_Delta_over_t"]
    checks = {}
    checks["orientation_only"] = a==b and reverse==b[::-1] and canonical(b)!=canonical(reverse)
    checks["band_centre_exact_transfer_domain"] = card["wave_number_times_spacing_over_pi"]==.5
    energy = card["relative_energy_above_band_bottom_over_t"]
    checks["incident_energy_matches_lead_dispersion"] = abs(energy-(2-2*np.cos(k)))<1e-14
    words = ["".join(bits) for bits in product("01", repeat=n) if bits.count("1")==card["ones_per_cycle"]]
    classes = Counter(canonical(word) for word in words)
    energies = {word:ring_energy(word,J,delta) for word in classes}
    checks["all_twenty_half_filled_words"] = len(words)==20 and sorted(classes.values())==[2,6,6,6]
    checks["two_ground_necklaces"] = {w for w,e in energies.items() if e==min(energies.values())}=={canonical(a),canonical(reverse)}
    checks["common_total_energy_both_runs"] = ring_energy(a,J,delta)==ring_energy(reverse,J,delta)==4 and 2*ring_energy(a,J,delta)+energy==10
    checks["six_is_first_chiral_binary_length"] = all(canonical(w)==canonical(w[::-1])
        for l in range(1,n) for w in map("".join, product("01", repeat=l)))
    same = check_contact(a,b,h,k,checks,"same")
    reversed_b = check_contact(a,reverse,h,k,checks,"reversed_B")
    checks["same_mark_reversal_is_uniform_origin_relabeling"] = all(
        mask(a, reverse, i, j) == tuple(int(a[(i+x)%n])*int(b[(n-1-j-x)%n]) for x in range(n))
        for i,j in product(range(n), repeat=2))
    checks["same_histogram"] = same["histogram"]=={"4/9":4,"4/5":30,"1":2}
    checks["reversed_histogram"] = reversed_b["histogram"]=={"1/2":6,"4/5":24,"1":6}
    contrast = Fraction(reversed_b["T"])-Fraction(same["T"])
    checks["positive_exact_transmission_difference"] = contrast==Fraction(19,1620)
    checks["opposite_reflection_difference"] = Fraction(reversed_b["R"])-Fraction(same["R"])==-contrast
    checks["two_contacts_order_control"] = (same["histograms_by_overlap_count"]["2"]=={"4/5":6}
        and reversed_b["histograms_by_overlap_count"]["2"]=={"1/2":6,"4/5":18})
    # At the band centre, propagation over two free cells gives -I. Strip
    # off the exterior free leads and only the separation parity remains.
    parity_den = {0: (4,0,4), 1: (4,0,0,0,1)}
    two_site_separations = {
        d: transmission_denominator(tuple(int(x in (0,d)) for x in range(n)))
        for d in range(1,n)
    }
    checks["two_barrier_spacing_parity_exact_polynomial"] = all(
        den == parity_den[d%2] for d,den in two_site_separations.items())
    checks["both_motifs_reversed_same_profile_up_to_spatial_mirror"] = all(
        mask(a[::-1], bb[::-1], (-ia)%n, (-ib)%n) == mask(a,bb,ia,ib)[::-1]
        for bb in (b,reverse) for ia,ib in product(range(n),repeat=2))
    checks["physical_label_swap_is_degenerate_with_reversal_for_this_motif"] = (
        canonical(reverse)==canonical("".join("1" if x=="0" else "0" for x in b)))
    checks["single_contact_exact_null"] = all(set(row["histograms_by_overlap_count"]["1"])=={"4/5"}
                                               for row in (same,reversed_b))
    diff_series = [Fraction(y)-Fraction(x) for x,y in zip(same["expansion"],reversed_b["expansion"])]
    checks["no_coupling_exact_null"] = same["expansion"][0]==reversed_b["expansion"][0]=="1"
    checks["Born_order_orientation_null"] = same["expansion"][2]==reversed_b["expansion"][2]=="-5/24"
    checks["first_orientation_term_quartic"] = diff_series==[0,0,0,0,Fraction(1,8)]
    failed = [name for name,passed in checks.items() if not passed]
    result = dict(id="G-R16",summary=dict(checks=len(checks),passed=len(checks)-len(failed),failed=failed),
                  total_asymptotic_energy_over_t=10, ring_classes={w:dict(energy=energies[w],multiplicity=m)
                  for w,m in sorted(classes.items())},same=same,reversed_B=reversed_b,
                  delta_T=str(contrast),delta_R=str(-contrast),
                  two_barrier_denominator_coefficients_by_separation=two_site_separations,
                  delta_T_coefficients_through_fourth_order=[str(v) for v in diff_series],
                  checks=[dict(name=name,passed=bool(ok)) for name,ok in checks.items()])
    OUT.with_suffix(".json").write_text(json.dumps(result,indent=2)+"\n")
    report = "\n".join([
        "# G-R16 Elastic contact between two six-event cycles", "",
        f"All {len(checks)-len(failed)} of {len(checks)} checks passed. The fixed comparison uses g/t=1, k=pi/2, and independent uniform origins.", "",
        "| B orientation | Mean transmission | Mean reflection |",
        "|---|---:|---:|", f"| Same as A | {same['T']} | {same['R']} |",
        f"| Reversed | {reversed_b['T']} | {reversed_b['R']} |", "",
        f"Reversing B changes transmission by {contrast} and reflection by {-contrast}. All 36 origin pairs per run contribute.",
        "A and B are distinguishable by conserved guide labels. Literal reversal of B uses 110100. Reversing about a given initial bit instead replaces the reversed cursor origin j by 5-j, a permutation of the same uniform ensemble.",
        "The band-centre relative energy is 2t. Both motifs contribute 4t each, giving the same 10t total on both exits.",
        "The transfer denominators have integer polynomial coefficients. The independent complex boundary solver checks both incidences, mirror symmetry and flux unitarity for every registry.",
        "A finite 288-state position/cursor Hamiltonian verifies the gauge reduction including entrance and exit links.", "",
        "The orientation contrast has zero constant and quadratic terms and first appears as +(g/t)^4/8.",
        "Among two-overlap registries the conditional mean transmission is 4/5 for equal orientation and 29/40 for reversed B. Every one-overlap registry gives 4/5.",
        "With exactly two active contacts separated by d cells, 4/T is 4+h^4 for odd d and 4+4h^2 for even d (h=g/t).",
        "The JSON includes every origin, exact denominators, transfer histograms, weak-coupling coefficients and maximum numerical errors.", ""])
    OUT.with_suffix(".md").write_text(report)
    print(json.dumps(result["summary"]))
    if failed:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
