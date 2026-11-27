#!/usr/bin/env python3
"""Resonant memory/reservoir exchange, one p and complete joint probe readout.

No fitted noise or phase. Compare full 64-state unitary dilation with a
derived two-state transfer matrix and all eight binary event histories.
The main J*tau is pi/4. Zero/full exchange are endpoint controls only.
"""
from __future__ import annotations

import hashlib
import itertools
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from verify_gr14_event_links import characteristic, pack_complex

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT/"output/gr15_event_memory"
I2 = np.eye(2)
P = np.diag([0., 1.])
RAISE = np.array([[0., 0.], [1., 0.]])
X = np.array([[0., 1.], [1., 0.]])
Y = np.array([[0., -1j], [1j, 0.]])


def kron(*factors):
    out = np.array([[1.]], complex)
    for factor in factors:
        out = np.kron(out, factor)
    return out


def one_site(op, site, n=3):
    return kron(*[op if j == site else I2 for j in range(n)])


def transfer(p, kappa):
    pi = np.array([1-p, p])
    return kappa*I2+(1-kappa)*pi[:, None]*np.ones((1, 2))


def paths(p, kappa, n):
    pi, t = np.array([1-p, p]), transfer(p, kappa)
    result = []
    for bits in itertools.product([0, 1], repeat=n):
        weight = pi[bits[0]]
        for j in range(1, n):
            weight *= t[bits[j], bits[j-1]]
        result.append((bits, float(weight)))
    return result


def functional(p, kappa, arguments):
    state = np.array([1-p, p], complex)
    t = transfer(p, kappa)
    for j, x in enumerate(arguments):
        if j:
            state = t@state
        state *= np.array([1., np.exp(-1j*x)])
    return state.sum()


def count_weights(p, kappa):
    """Closed polynomial, independently of the path enumeration."""
    aa, bb = 1-(1-kappa)*p, (1-kappa)*p
    cc, dd = (1-kappa)*(1-p), 1-(1-kappa)*(1-p)
    s = p*(1-p)*(1-kappa)
    return np.array([(1-p)*aa**2, s*(2*aa+cc), s*(2*dd+bb), p*dd**2])


def unitary_model(charges, p, a, theta, coherent_reservoir=False):
    """System x M x R1 x R2; no reservoir is discarded in this evolution."""
    d = len(charges)
    q = np.diag(charges)
    pm = one_site(P, 0)
    phase = expm(-1j*a*np.kron(q, pm))
    exchange = []
    for r in [1, 2]:
        h = one_site(RAISE, 0)@one_site(RAISE.conj().T, r)
        exchange.append(np.kron(np.eye(d), expm(-1j*theta*(h+h.conj().T))))
    u = phase@exchange[1]@phase@exchange[0]@phase
    tau = np.diag([1-p, p])
    r = np.array([np.sqrt(1-p), np.sqrt(p)])
    bath = np.outer(r, r) if coherent_reservoir else tau
    initial = kron(np.ones((d, d))/d, tau, bath, bath)
    full = u@initial@u.conj().T
    reduced = np.trace(full.reshape(d, 8, d, 8), axis1=1, axis2=3)
    return reduced, full, u, initial, phase, exchange


def reduce_qubits(rho, keep, n=3):
    tensor = rho.reshape([2]*(2*n))
    active = n
    for site in reversed(range(n)):
        if site not in keep:
            tensor = np.trace(tensor, axis1=site, axis2=site+active)
            active -= 1
    return tensor.reshape(2**len(keep), 2**len(keep))


def readable_rate(coherence, x, n=3):
    # Only used at fixtures whose phase is on the branch from x=0.
    return None if abs(coherence) < 1e-12 else float(-np.angle(coherence)/(n*x))


def run():
    card = json.loads((ROOT/"data/EVENT_MEMORY_CARD.json").read_text())
    parent = json.loads((ROOT/card["parent_card"]).read_text())
    a = np.pi*parent["a_over_pi"]
    qa, qb = parent["clock_charges"]
    charges = np.array([qa*aa+qb*bb+ll for aa, bb, ll in itertools.product([0, 1], repeat=3)])
    checks, exact_errors, rows = [], [], []

    def check(name, ok):
        checks.append({"name": name, "passed": bool(ok)})

    def close(name, actual, expected, tol=4e-12):
        error = float(np.max(np.abs(np.asarray(actual)-np.asarray(expected))))
        if tol == 4e-12:
            exact_errors.append(error)
        check(name, np.isfinite(error) and error < tol)

    for path, digest in card["preserved_sha256"].items():
        check("preserved:"+path, hashlib.sha256((ROOT/path).read_bytes()).hexdigest() == digest)
    fractions = [card["main_Jtau_over_pi"]]+card["endpoint_controls_Jtau_over_pi"]
    h_exchange = np.kron(RAISE, RAISE.conj().T)+np.kron(RAISE.conj().T, RAISE)
    bare_pair = np.kron(P, I2)+np.kron(I2, P)
    close("resonant_exchange_conserves_bare_energy", h_exchange@bare_pair-bare_pair@h_exchange, np.zeros((4, 4)))

    for p in card["p_fixtures"]:
        pi = np.array([1-p, p])
        tau = np.diag(pi)
        for frac in fractions:
            theta = np.pi*frac
            kappa = float(np.cos(theta)**2)
            tag = f"p={p:g}:theta/pi={frac:g}"
            t = transfer(p, kappa)
            v = expm(-1j*theta*h_exchange)
            close(tag+":exchange_unitary", v.conj().T@v, np.eye(4))
            expected_v = np.array([[1, 0, 0, 0], [0, np.cos(theta), -1j*np.sin(theta), 0],
                                   [0, -1j*np.sin(theta), np.cos(theta), 0], [0, 0, 0, 1]])
            close(tag+":exchange_closed_form", v, expected_v)
            # Derive columns of T from the quantum reservoir collision.
            actual_t = np.zeros((2, 2))
            for m in [0, 1]:
                memory = np.diag([1-m, m])
                pair = v@np.kron(memory, tau)@v.conj().T
                output = np.trace(pair.reshape(2, 2, 2, 2), axis1=1, axis2=3)
                actual_t[:, m] = np.diag(output).real
                close(tag+f":memory_stays_diagonal:{m}", output-np.diag(np.diag(output)), np.zeros((2, 2)))
            close(tag+":quantum_derived_transition", actual_t, t)
            close(tag+":stationary_same_p", t@pi, pi)
            close(tag+":stochastic_columns", t.sum(axis=0), [1, 1])
            close(tag+":detailed_balance", pi[0]*t[1, 0], pi[1]*t[0, 1])
            # Calibrate retention using an independent occupation correlation.
            lag_cov = pi[1]*t[1, 1]-p*p
            close(tag+":occupation_calibrates_kappa", lag_cov/(p*(1-p)), kappa)
            for lag in [1, 2, 4]:
                cov = pi[1]*np.linalg.matrix_power(t, lag)[1, 1]-p*p
                close(tag+f":lag_covariance:{lag}", cov, p*(1-p)*kappa**lag)

            histories = paths(p, kappa, 3)
            w = np.zeros(4)
            for bits, weight in histories:
                w[sum(bits)] += weight
            close(tag+":count_polynomial", w, count_weights(p, kappa))
            close(tag+":all_history_probability", w.sum(), 1)
            check(tag+":history_nonnegative", w.min() >= -4e-12)
            count = np.arange(4)
            close(tag+":same_mean_progress", w@count, 3*p)
            close(tag+":count_variance", w@(count-3*p)**2, p*(1-p)*(3+4*kappa+2*kappa*kappa))
            close(tag+":count_third_cumulant", w@(count-3*p)**3,
                  p*(1-p)*(1-2*p)*(3+12*kappa+12*kappa*kappa))
            args = np.array([.37, -.81, 1.19])
            explicit = sum(weight*np.exp(-1j*(args@bits)) for bits, weight in histories)
            close(tag+":nonconstant_functional", functional(p, kappa, args), explicit)

            rho, full, u, initial, phase, exchanges = unitary_model(charges, p, a, theta)
            close(tag+":full_unitary_64_states", u.conj().T@u, np.eye(64))
            close(tag+":all_quantum_branches_trace", np.trace(full), 1)
            close(tag+":global_inverse_restores_state", u.conj().T@full@u, initial)
            total_bare = np.kron(np.diag(charges), np.eye(8))+np.kron(np.eye(8), sum(one_site(P, j) for j in range(3)))
            close(tag+":full_bare_energy_conservation", u.conj().T@total_bare@u, total_bare)
            moments = np.exp(-1j*a*(charges[:, None]-charges[None, :])[:, :, None]*count)
            correlation = moments@w
            close(tag+":all_probe_coherences_from_one_rule", rho, correlation/8)
            check(tag+":Schur_channel_CP", np.linalg.eigvalsh(correlation).min() > -4e-12)
            close(tag+":Schur_channel_TP", np.diag(correlation), np.ones(8))
            close(tag+":all_system_populations_preserved", np.diag(rho), np.ones(8)/8)

            # Full X/Y three-probe table: all 8 outcomes in all 8 settings.
            # Aggregate one check per complete table, not one inflated check per cell.
            tables = []
            for settings in itertools.product([0., np.pi/2], repeat=3):
                actual_probs, predicted_probs = [], []
                for signs in itertools.product([1., -1.], repeat=3):
                    ket = np.array([1.], complex)
                    for angle, sign in zip(settings, signs):
                        ket = np.kron(ket, np.array([1, sign*np.exp(1j*angle)])/np.sqrt(2))
                    actual_probs.append(float(np.vdot(ket, rho@ket).real))
                    predicted_probs.append(float(sum(w[k]*np.prod((1+np.array(signs)*np.cos(k*a*np.array([qa, qb, 1])+settings))/2) for k in count)))
                tables.append({"analysis_phases": list(settings), "outcome_order": "+++ ++- +-+ +-- -++ -+- --+ ---", "probabilities": actual_probs})
                close(tag+f":joint_Born_table:{settings}", actual_probs, predicted_probs)
                close(tag+f":all_outcomes_sum:{settings}", sum(actual_probs), 1)
                check(tag+f":nonnegative_outcomes:{settings}", min(actual_probs) > -4e-12)
            c_a = 2*reduce_qubits(rho, [0])[1, 0]
            c_b = 2*reduce_qubits(rho, [1])[1, 0]
            loop = 2*reduce_qubits(rho, [2])[1, 0]
            joint = 4*reduce_qubits(rho, [0, 2])[3, 0]
            close(tag+":A_clock", c_a, functional(p, kappa, [a*qa]*3))
            close(tag+":B_clock", c_b, functional(p, kappa, [a*qb]*3))
            close(tag+":loop", loop, functional(p, kappa, [a]*3))
            close(tag+":joint_A_loop", joint, functional(p, kappa, [a*(qa+1)]*3))
            close(tag+":joint_real_quadrature", np.trace(rho@(kron(X, I2, X)-kron(Y, I2, Y))), joint.real)
            close(tag+":joint_imaginary_quadrature", np.trace(rho@(kron(Y, I2, X)+kron(X, I2, Y))), joint.imag)
            if frac == card["main_Jtau_over_pi"]:
                check(tag+":joint_not_product_of_marginals", abs(joint-c_a*loop) > .001)
                check(tag+":loop_not_product_of_links", abs(loop-characteristic(p, a)**3) > .1)
            if p == .5:
                close(tag+":balanced_loop_polynomial", loop, (3*(1+kappa)**2-4)/8)
                for x in [.1, .4, .9]:
                    amplitude = np.cos(x/2)*(1-(1+kappa)**2*np.sin(x/2)**2)
                    close(tag+f":balanced_factorization:{x}", functional(p, kappa, [x]*3), np.exp(-1.5j*x)*amplitude)
            if frac == .5:
                close(tag+":fresh_G_R14_limit", correlation, characteristic(p, a*(charges[:, None]-charges[None, :]))**3)
            if frac == 0:
                close(tag+":reused_G_R14_limit", correlation, characteristic(p, 3*a*(charges[:, None]-charges[None, :])) )
            rows.append({"p": p, "Jtau_over_pi": frac, "kappa": kappa, "count_weights": w.tolist(),
                         "clock_A": {"coherence": pack_complex(c_a), "visibility": float(abs(c_a)), "finite_three_event_fractional_rate": readable_rate(c_a, a*qa)},
                         "clock_B": {"coherence": pack_complex(c_b), "visibility": float(abs(c_b)), "finite_three_event_fractional_rate": readable_rate(c_b, a*qb)},
                         "loop": {"coherence": pack_complex(loop), "visibility": float(abs(loop)), "principal_phase": float(np.angle(loop))},
                         "joint_A_loop": pack_complex(joint), "incorrect_marginal_product": pack_complex(c_a*loop), "joint_XY_tables": tables})

    # Explicitly expose the reservoir state assumption: p alone is insufficient
    # for a bath that also carries coherent phase relative to M.
    classical, _, _, _, _, _ = unitary_model(charges, .25, a, np.pi/4)
    coherent, _, _, _, _, _ = unitary_model(charges, .25, a, np.pi/4, coherent_reservoir=True)
    coherence_counterexample = float(np.linalg.norm(classical-coherent))
    check("same_p_coherent_reservoir_changes_joint_response", coherence_counterexample > .01)
    critical = 2/np.sqrt(3)-1
    close("balanced_loop_visibility_zero", functional(.5, critical, [a]*3), 0)
    x_zero = 2*np.arcsin(2/3)
    close("balanced_main_first_clock_visibility_zero", functional(.5, .5, [x_zero]*3), 0)
    close("equal_charge_relative_channel_protected", functional(.25, .5, [0., 0., 0.]), 1)
    small_rows = []
    # Refine the argument used to test the asymptotic coefficient; no physical
    # clock charge or collision parameter is changed in the main fixtures.
    for x in [.02, .01, .005]:
        actual = readable_rate(functional(.25, .5, [x]*3), x)
        predicted_coefficient = .25*.75*.5*(1+2*.5)**2/6
        error = abs((.25-actual)/x**2-predicted_coefficient)
        close(f"generic_common_rate_failure_coefficient:{x}", (.25-actual)/x**2, predicted_coefficient, 1e-5)
        small_rows.append({"x": x, "finite_fractional_rate": actual, "coefficient_error": error})
    check("asymptotic_coefficient_second_order_convergence",
          3.9 < small_rows[0]["coefficient_error"]/small_rows[1]["coefficient_error"] < 4.1)

    failed = [c["name"] for c in checks if not c["passed"]]
    result = {"id": "G-R15", "summary": {"checks": len(checks), "passed": len(checks)-len(failed), "failed": failed},
              "max_exact_identity_error": max(exact_errors), "fixtures": rows,
              "balanced_critical_kappa": critical, "balanced_main_first_phase_zero_argument": x_zero,
              "coherent_reservoir_counterexample_Frobenius_distance": coherence_counterexample,
              "small_argument_checks": small_rows, "checks": checks,
              "scope": card["status"], "not_claimed": card["not_claimed"]}
    OUT.with_suffix(".json").write_text(json.dumps(result, indent=2)+"\n")
    lines = ["# G-R15 Physical event memory from resonant excitation exchange", "",
             f"{result['summary']['passed']}/{len(checks)} checks pass. Main J*tau=pi/4, kappa=1/2; endpoints are controls, not a scan.", "",
             "One persistent M and two outgoing reservoir qubits generate three events.",
             "All have the same initial diagonal occupation p. The unchanged probe gate acts on the sum of A, B and loop charges.",
             "The exchange Hamiltonian derives T=kappa I+(1-kappa) pi 1^T; no observable gets a separate noise or phase fit.", "",
             "| p | kappa | A fraction | B fraction | A visibility | B visibility | loop Re W | loop Im W |",
             "|---:|---:|---:|---:|---:|---:|---:|---:|"]
    def rate_text(value):
        return "undefined (zero visibility)" if value is None else f"{value:.9f}"
    for row in rows:
        ca, cb, w = row["clock_A"], row["clock_B"], row["loop"]["coherence"]
        lines.append(f"| {row['p']:.2f} | {row['kappa']:.2f} | {rate_text(ca['finite_three_event_fractional_rate'])} | {rate_text(cb['finite_three_event_fractional_rate'])} | {ca['visibility']:.9f} | {cb['visibility']:.9f} | {w['real']:.9f} | {w['imag']:.9f} |")
    lines += ["", "## Independent calibration and a shared prediction", "",
              "p is the stationary occupation; kappa is the lag-one occupation covariance divided by p(1-p), for 0<p<1.",
              "One p alone cannot determine J*tau or the memory lifetime. Both are shared across every probe.",
              "The JSON contains all eight X/Y settings and eight outcomes for simultaneous A/B/loop readout, not postselected fringes.",
              "At p=1/4, kappa=1/2, J_Aloop=0.466143377-0.085629538i; multiplying marginals incorrectly gives 0.393127920-0.206260097i.", "",
              "## Main physical result", "",
              "At p=1/2, W=[3(1+kappa)^2-4]/8. Fresh events give -1/8; the specified exchange gives +11/32; no exchange gives 1.",
              "Changing memory flips the loop phase at kappa=2/sqrt(3)-1, where visibility vanishes and phase is undefined.",
              "At the main setting, the first clock visibility zero is x=2 asin(2/3), so the readable half-rate band narrows.",
              "Memory can increase loop visibility while reducing individual clock visibility. It does not universally preserve coherence.",
              "The old Gram identity remains true for its three rays; the correlated physical loop is no longer their product.", "",
              "## Scope and next step", "",
              "This is a concrete energy-conserving exchange mechanism at the Hamiltonian level, not a fabricated device calibration.",
              "Diagonal stationary reservoirs replace the old pure register supply explicitly. Equal p with coherent reservoirs does not give the same predictions.",
              "For a positive-gap Gibbs supply, p=1/(1+exp(beta epsilon)); exact p=1/2 requires beta epsilon=0 or an engineered unpolarized source.",
              "The commuting probe statistics still have a classical hidden-Markov representation. No unique quantum-time or irreversible-decay claim is made.",
              "Next calibrate occupation and memory correlation independently and test the joint table; alternatively specify a symmetry-protected balanced supply.",
              "Controller costs remain an implementation side branch. The open TeX is updated in place; the exported G-R14 PDF remains an older snapshot.", ""]
    OUT.with_suffix(".md").write_text("\n".join(lines))
    print(json.dumps(result["summary"], indent=2))
    print("max exact residual", result["max_exact_identity_error"])
    print("same-p coherent-reservoir counterexample", coherence_counterexample)
    if failed:
        raise SystemExit(1)


if __name__ == "__main__":
    run()
