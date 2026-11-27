#!/usr/bin/env python3
"""Stationary inclusive two-port scattering with two freely slipping cyclic pointers."""
import json
from fractions import Fraction
from pathlib import Path
import numpy as np
from scipy import sparse
from scipy.linalg import block_diag, solve
from scipy.sparse.linalg import splu

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "output/gr17_slipping_cycles"
N, D = 6, 36
I = np.eye(D)
TOL = 3e-12


def modes(s, energy):
    # Real orthonormal sine/cosine frame of the two periodic Laplacians.
    # In a degenerate shell the incident density and outgoing sum are invariant
    # under a change to complex travelling pointer waves.
    x = np.arange(N)
    q = 2*np.pi*x/N
    columns = [np.ones(N)/np.sqrt(N), np.cos(q)/np.sqrt(3),
               np.cos(2*q)/np.sqrt(3), (-1.)**x/np.sqrt(N),
               np.sin(2*q)/np.sqrt(3), np.sin(q)/np.sqrt(3)]
    base = np.column_stack(columns)
    Q = np.kron(base, base)
    one_shell = np.array([0,1,3,4,3,1])
    shells = (one_shell[:,None]+one_shell).ravel()
    eps = s*shells
    cosine = 1-(energy-eps)/2
    if np.any(np.abs(cosine)>=1):
        raise ValueError("The present on-shell solver requires all channels strictly open.")
    k = np.arccos(cosine)
    z = np.exp(1j*k)
    v = 2*np.sin(k)
    return Q, shells, eps, k, z, v


def matrices(a, b, g, s):
    shift = np.roll(np.eye(N),1,axis=0)
    lap = 2*np.eye(N)-shift-shift.T
    internal = s*(np.kron(lap,np.eye(N))+np.kron(np.eye(N),lap))
    bits = [np.array(list(w),int) for w in (a,b)]
    onsite = [internal+np.diag(g*np.kron(np.roll(bits[0],-x),np.roll(bits[1],-x)))
              for x in range(N)]
    return internal, onsite


def boundary(onsite, energy, Q, z, v):
    """Solve the physical pointer-position finite problem with both incident leads."""
    Z = (Q*z)@Q.T
    eye = sparse.eye(D,format="csc")
    blocks = [[None]*N for _ in range(N)]
    for x, B in enumerate(onsite):
        blocks[x][x]=sparse.csc_matrix((energy-2)*I-B+(Z if x in (0,N-1) else 0))
        if x:
            blocks[x][x-1]=blocks[x-1][x]=eye
    A = sparse.bmat(blocks,format="csc")
    rhs = np.zeros((N*D,2*D),complex)
    rhs[:D,:D]=rhs[-D:,D:]=Q*(1j*np.sqrt(v))
    wave=splu(A).solve(rhs)
    S = np.vstack([np.sqrt(v)[:,None]*(Q.T@wave[sl]) for sl in (slice(D),slice(-D,None))])-np.eye(2*D)
    return S, float(np.max(np.abs(A@wave-rhs)))


def transfer(onsite, energy, Q, z, v):
    """Independent travelling-wave matching by transfer, with identical endpoint phases."""
    eye = np.eye(D)
    null = np.zeros_like(eye)
    prod = np.eye(2*D)
    for B in onsite:
        lead = (2-energy)*eye+Q.T@B@Q
        prod=np.block([[lead,-eye],[eye,null]])@prod
    Z, invZ = np.diag(z), np.diag(1/z)
    left=np.block([[eye,eye],[invZ,Z]])
    right=np.block([[Z,invZ],[eye,eye]])
    L=solve(right,prod@left)
    A,B,C,K = L[:D,:D],L[:D,D:],L[D:,:D],L[D:,D:]
    r, t_back = np.hsplit(solve(K,np.hstack([-C,eye])),2)
    S = np.block([[r,t_back],[A+B@r,B@t_back]])
    speeds=np.tile(np.sqrt(v),2)
    return S*(speeds[:,None]/speeds)


def observables(S, shell):
    R, T = (np.abs(S[sl,:D])**2 for sl in (slice(D),slice(D,None)))
    changed=shell[:,None]!=shell
    es=np.unique(shell)
    joint = lambda P: [[float(P[np.ix_(shell==eo,shell==ei)].sum()/D)
                        for ei in es] for eo in es]
    return dict(T=T.sum()/D,R=R.sum()/D,unchanged_energy_T=T[~changed].sum()/D,
                changed_energy_T=T[changed].sum()/D,
                changed_energy_R=R[changed].sum()/D,changed_energy_either=(T+R)[changed].sum()/D,
                joint_T_by_out_in_shell=joint(T),joint_R_by_out_in_shell=joint(R),
                shell_incident=[dict(shell=int(e),degeneracy=int(np.sum(shell==e)),
                                     T=float(T[:,shell==e].sum()/np.sum(shell==e)),
                                     R=float(R[:,shell==e].sum()/np.sum(shell==e)))
                                for e in np.unique(shell)])


def maxabs(arr):
    return float(np.max(np.abs(arr)))


def gauge_error(a,b,h,s):
    # Compare the literal mounted-pointer Hamiltonian and the gauged one,
    # including the entrance/exit links and the independent slips at every x.
    internal, onsite = matrices(a,b,h,s)
    shift=np.roll(np.eye(N),1,axis=0)
    U=np.kron(shift,shift)
    xs=range(-1,N+1)
    frame=sparse.block_diag([np.linalg.matrix_power(U,min(N,max(0,x))) for x in xs],format="csr")
    raw=sparse.lil_matrix((len(xs)*D,len(xs)*D))
    reduced=raw.copy()
    for i,x in enumerate(xs):
        sl=slice(D*i,D*(i+1))
        raw[sl,sl]=2*I+(onsite[0] if 0<=x<N else internal)
        reduced[sl,sl]=2*I+(onsite[x] if 0<=x<N else internal)
        if x<xs[-1]:
            nxt=slice(D*(i+1),D*(i+2))
            hop=U if 0<=x<N else I
            raw[nxt,sl],raw[sl,nxt]=-hop,-hop.T
            reduced[nxt,sl],reduced[sl,nxt]=-I,-I
    residual=(frame.T@raw.tocsr()@frame-reduced.tocsr()).tocsr()
    return float(np.max(np.abs(residual.data),initial=0))


def main():
    from gr17_contact_resolvent import contact_smatrix
    card=json.loads((ROOT/"data/SLIPPING_CYCLES_CARD.json").read_text())
    old_card=json.loads((ROOT/"data/CYCLE_CONTACT_CARD.json").read_text())
    old=json.loads((ROOT/"output/gr16_cycle_contact.json").read_text())
    a,b,rev=card["motif_A"],card["motif_B_same"],card["motif_B_reversed"]
    h,s=card["g_over_t"],card["s_over_t"]
    E=card["E_total_over_t"]-8*card["J_over_t"]
    tiny=card["continuity_control_s_over_t"]
    checks,metrics={},{}
    def check(name, cond):
        checks[name]=bool(cond)
    def residual(name,value,atol=TOL):
        metrics[name]=float(value)
        check(name,value<atol)
    check("single_reversal_preserves_R16_fixture", a==b==old_card["cycle_A"] and
          rev==b[::-1]==old_card["cycle_B_reversed"] and
          card["J_over_t"]==old_card["ring_J_over_t"] and
          card["Delta_over_t"]==old_card["ring_Delta_over_t"] and h==old_card["contact_g_over_t"])
    check("declared_fixed_energy_and_nonzero_slip",E==2 and card["E_total_over_t"]==10 and s==1/8)
    Q,sh,eps,k,z,v=modes(s,E)
    check("all_36_mode_pairs_open_away_from_threshold",len(v)==D and np.min(v)>1.7)
    residual("equal_total_energy_all_in_out_channels",maxabs(8+eps+2-2*np.cos(k)-10))
    residual("real_mode_frame_is_orthogonal",maxabs(Q.T@Q-I))
    H_int,_=matrices(a,b,h,s)
    residual("analytic_rotor_modes_diagonalize_free_H",maxabs(Q.T@H_int@Q-np.diag(eps)))
    check("two_rotors_independently_hop_while_relative_coordinate_is_fixed",
          np.all(np.sum(np.isclose(H_int,-s),axis=1)==4))
    free_coeff=np.exp(1j*k*(N-1))
    zero=np.zeros((D,D))
    Sfree=np.block([[zero,np.diag(free_coeff)],[np.diag(free_coeff),zero]])
    # Independent complex Fourier (positive exponent) versus real mode frame.
    x=np.arange(N)
    F=np.exp(2j*np.pi*np.outer(x,x)/N)/np.sqrt(N)
    W=Q.T@np.kron(F,F)
    W2=block_diag(W,W)
    shell_basis_error=0.
    outs,rigid,small={}, {},{}
    for label,bb in (("same",b),("reversed_B",rev)):
        _,onsite=matrices(a,bb,h,s)
        S,res=boundary(onsite,E,Q,z,v)
        St=transfer(onsite,E,Q,z,v)
        Sf=contact_smatrix(a,bb,s,h,E)
        outs[label]=observables(S,sh)
        travelling=observables(Sf,sh)
        # Compare complete joint energy data in two degenerate-mode bases:
        # uniform incoming flux and the outgoing trace must both be invariant.
        shell_basis_error=max(shell_basis_error,*(
            maxabs(np.asarray(outs[label][table])-np.asarray(travelling[table]))
            for table in ("joint_T_by_out_in_shell","joint_R_by_out_in_shell")))
        residual(label+"_stationary_boundary_residual",res)
        residual(label+"_full_independent_transfer_matrix_agreement",maxabs(S-St))
        residual(label+"_full_independent_contact_resolvent_agreement",maxabs(S-W2@Sf@W2.conj().T))
        residual(label+"_flux_unitarity_both_ports_all_inputs",maxabs(S.conj().T@S-np.eye(2*D)))
        residual(label+"_reciprocal_amplitudes_real_channel_frame",maxabs(S-S.T))
        residual(label+"_both_ports_exhaust_each_incident_current",
                 maxabs((np.abs(S[:,:D])**2).sum(axis=0)-1))
        residual(label+"_mounted_pointer_gauge_equivalence",gauge_error(a,bb,h,s))
        _,flipped=matrices(a[::-1],bb[::-1],h,s)
        Smirror,_=boundary(flipped,E,Q,z,v)
        mirror=observables(Smirror,sh)
        residual(label+"_simultaneous_reversal_inclusive_T_null",abs(mirror["T"]-outs[label]["T"]))
        check(label+"_actual_total_rotor_energy_exchange",outs[label]["changed_energy_either"]>1e-6)
        _,off=matrices(a,bb,0,s)
        Soff,_=boundary(off,E,Q,z,v)
        residual(label+"_zero_contact_free_propagation",maxabs(Soff-Sfree))

        # At zero slip, transform the channel outputs back to 36 literal initial
        # positions and compare each transmission to the exact G-R16 answer.
        Q0,_,e0,_,z0,v0=modes(0,E)
        _,fixed=matrices(a,bb,h,0)
        S0,_=boundary(fixed,E,Q0,z0,v0)
        rigid[label]=observables(S0,np.zeros(D,dtype=int))["T"]
        pos=block_diag(Q0,Q0)@S0@block_diag(Q0.T,Q0.T)
        trpos=pos[D:,:D]
        offdiag=1-I
        residual(label+"_frozen_no_origin_change",max(
            maxabs(pos[i*D:(i+1)*D,j*D:(j+1)*D]*offdiag) for i in range(2) for j in range(2)))
        expected={tuple(row["origins"]):float(Fraction(row["transmission"])) for row in old[label]["origins"]}
        terr=[abs(default-abs(trpos[N*i+j,N*i+j])**2) for (i,j),default in expected.items()]
        check(label+"_all_R16_origins_present",len(expected)==D)
        residual(label+"_exact_R16_each_transmission",max(terr))
        residual(label+"_exact_R16_mean_transmission",abs(rigid[label]-float(Fraction(old[label]["T"]))))
        residual(label+"_no_slip_exactly_zero_internal_energy",maxabs(e0))
        Qe,_,_,_,ze,ve=modes(tiny,E)
        _,oe=matrices(a,bb,h,tiny)
        Se,_=boundary(oe,E,Qe,ze,ve)
        small[label]=float(np.sum(np.abs(Se[D:,:D])**2)/D)
        residual(label+"_one_sided_continuity_control",abs(small[label]-rigid[label]),3e-5)

    delta={key:float(outs["reversed_B"][key]-outs["same"][key]) for key in
           ("T","R","unchanged_energy_T","changed_energy_T","changed_energy_R","changed_energy_either")}
    residual("two_exits_contrasts_cancel",abs(delta["T"]+delta["R"]))
    residual("transmitted_shell_parts_exhaust_contrast",
             abs(delta["T"]-delta["unchanged_energy_T"]-delta["changed_energy_T"]))
    # These are checks on the computation, not a requirement to find a nonzero
    # answer. Classify separately at the verified absolute numerical tolerance.
    resolution=1e-10
    resolved=abs(delta["T"])>resolution
    gr16_delta=float(Fraction(old["delta_T"]))
    residual("rigid_exact_R16_orientation_contrast",abs(rigid["reversed_B"]-rigid["same"]-gr16_delta))
    residual("uniform_flux_joint_shell_data_basis_independent_both_preparations",shell_basis_error)
    failed=[name for name,ok in checks.items() if not ok]
    summary=dict(checks=len(checks),passed=len(checks)-len(failed),failed=failed)
    data=dict(id="G-R17",summary=summary,fixed_energy=card["E_total_over_t"],slip=s,
              energy_units="t",joint_shell_convention="rows: outgoing; columns: incident. Uniform flux weights included. Shell index times s gives the total rotor energy.",
              shells=np.unique(sh).tolist(),min_flux_speed=float(v.min()),max_flux_speed=float(v.max()),
              same=outs["same"],reversed_B=outs["reversed_B"],delta_reversed_minus_same=delta,
              classification=("resolved nonzero contrast" if resolved else "consistent with zero at numerical resolution"),
              numerical_zero_resolution=resolution,zero_slip_T=rigid,tiny_slip_T=small,
              residuals=metrics,checks=[dict(name=n,passed=ok) for n,ok in checks.items()])
    OUT.with_suffix(".json").write_text(json.dumps(data,indent=2)+"\n")
    md=["# G-R17 Two six-event cycles with independent local slip","",
        f"Checks: {summary['passed']}/{summary['checks']}. "+
        f"Fixed total energy {card['E_total_over_t']}t, g/t={h}, s/t={s}; equal incident flux per mode.","",
        "| Preparation | Inclusive T | Inclusive R | Transmitted, changed total rotor energy | Either exit, changed total rotor energy |",
        "|---|---:|---:|---:|---:|"]
    for label,row in outs.items():
        md.append(f"| {label} | {row['T']:.12f} | {row['R']:.12f} | {row['changed_energy_T']:.12f} | {row['changed_energy_either']:.12f} |")
    md+=["",f"Reversing B changes inclusive T by {delta['T']:+.12f} ({100*delta['T']:+.9f} percentage points). "+
         f"Classification: {data['classification']}.",
         f"The changed-rotor-energy transmission contribution changes by {delta['changed_energy_T']:+.12f}; "+
         f"the same-energy contribution by {delta['unchanged_energy_T']:+.12f}.",
         "Each primary port probability includes all outgoing internal eigenstates, with longitudinal speed factors. The diagnostic contributions classify total rotor energy, not individual states within a degenerate shell.",
         "The rotor Laplacians are present in both asymptotic leads and the collision. Motifs stay rigid; cursor positions can slip even at fixed relative displacement.",
         "No-slip per-registry and inclusive results reproduce G-R16, including 125/162, 47/60 and their difference 19/1620. No-contact and simultaneous-reversal orientation contrasts vanish.",
         "The JSON contains both joint incoming/outgoing rotor-shell probability tables, analytic rigid benchmarks and measured residuals for the two-port scattering matrix.",""]
    OUT.with_suffix(".md").write_text("\n".join(md))
    print(json.dumps(summary))
    if failed: raise SystemExit(1)


if __name__=="__main__":
    main()
