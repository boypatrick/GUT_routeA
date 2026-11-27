# G-R15 Physical event memory from resonant excitation exchange

374/374 checks pass. Main J*tau=pi/4, kappa=1/2; endpoints are controls, not a scan.

One persistent M and two outgoing reservoir qubits generate three events.
All have the same initial diagonal occupation p. The unchanged probe gate acts on the sum of A, B and loop charges.
The exchange Hamiltonian derives T=kappa I+(1-kappa) pi 1^T; no observable gets a separate noise or phase fit.

| p | kappa | A fraction | B fraction | A visibility | B visibility | loop Re W | loop Im W |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.25 | 0.50 | 0.231629158 | 0.161355706 | 0.868024374 | 0.585325201 | 0.507812500 | -0.060892411 |
| 0.25 | 1.00 | 0.204832765 | -0.000000000 | 0.790569415 | 0.500000000 | 1.000000000 | 0.000000000 |
| 0.25 | 0.00 | 0.245641993 | 0.231631437 | 0.925593908 | 0.732377603 | 0.156250000 | -0.243569645 |
| 0.50 | 0.50 | 0.500000000 | 0.500000000 | 0.820340113 | 0.378886114 | 0.343750000 | 0.000000000 |
| 0.50 | 1.00 | 0.500000000 | undefined (zero visibility) | 0.707106781 | 0.000000000 | 1.000000000 | 0.000000000 |
| 0.50 | 0.00 | 0.500000000 | 0.500000000 | 0.901221065 | 0.649519053 | -0.125000000 | -0.000000000 |

## Independent calibration and a shared prediction

p is the stationary occupation; kappa is the lag-one occupation covariance divided by p(1-p), for 0<p<1.
One p alone cannot determine J*tau or the memory lifetime. Both are shared across every probe.
The JSON contains all eight X/Y settings and eight outcomes for simultaneous A/B/loop readout, not postselected fringes.
At p=1/4, kappa=1/2, J_Aloop=0.466143377-0.085629538i; multiplying marginals incorrectly gives 0.393127920-0.206260097i.

## Main physical result

At p=1/2, W=[3(1+kappa)^2-4]/8. Fresh events give -1/8; the specified exchange gives +11/32; no exchange gives 1.
Changing memory flips the loop phase at kappa=2/sqrt(3)-1, where visibility vanishes and phase is undefined.
At the main setting, the first clock visibility zero is x=2 asin(2/3), so the readable half-rate band narrows.
Memory can increase loop visibility while reducing individual clock visibility. It does not universally preserve coherence.
The old Gram identity remains true for its three rays; the correlated physical loop is no longer their product.

## Scope and next step

This is a concrete energy-conserving exchange mechanism at the Hamiltonian level, not a fabricated device calibration.
Diagonal stationary reservoirs replace the old pure register supply explicitly. Equal p with coherent reservoirs does not give the same predictions.
For a positive-gap Gibbs supply, p=1/(1+exp(beta epsilon)); exact p=1/2 requires beta epsilon=0 or an engineered unpolarized source.
The commuting probe statistics still have a classical hidden-Markov representation. No unique quantum-time or irreversible-decay claim is made.
Next calibrate occupation and memory correlation independently and test the joint table; alternatively specify a symmetry-protected balanced supply.
Controller costs remain an implementation side branch. The open TeX is updated in place; the exported G-R14 PDF remains an older snapshot.
