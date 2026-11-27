"""Outgoing free-lead resolvent restricted to physically occupied contacts.

Independent G-R17 solver. Uses no block transfer or finite-device boundary
solver. Units: t = lattice spacing = hbar = 1. Both ideal leads must have
all channels propagating. The two port reference planes are x=0 and x=5.
"""

import numpy as np


def contact_smatrix(a, b, slip, coupling, total_above_rings=2.0):
    """Two-port unit-flux S; each port uses modes (m,n) in +i Fourier order."""
    a = np.asarray([int(bit) for bit in a])
    b = np.asarray([int(bit) for bit in b])
    n = len(a)
    if len(b) != n or n < 2:
        raise ValueError("equal motif lengths >= 2 are required")
    idx = np.arange(n)
    q = 2*np.pi*idx/n
    F1 = np.exp(1j*np.outer(idx, q))/np.sqrt(n)
    F = np.kron(F1, F1)
    e1 = 2*slip*(1-np.cos(q))
    eps = (e1[:, None]+e1[None, :]).ravel()
    cosine = 1-(total_above_rings-eps)/2
    if np.any(np.abs(cosine) >= 1):
        raise ValueError("a threshold or closed channel requires a different lead treatment")
    k = np.arccos(cosine)
    v = 2*np.sin(k)
    free = np.diag(np.exp(1j*(n-1)*k))
    s0 = np.block([[np.zeros_like(free), free], [free, np.zeros_like(free)]])
    if coupling == 0:
        return s0

    # Form V = coupling * P P^dagger; P embeds one column per active triple
    # (x,i,j). For the two half-filled six-event cycles P has 6*3*3=54 columns.
    x, i, j = np.nonzero(a[(idx[:, None, None]+idx[None, :, None]) % n] *
                         b[(idx[:, None, None]+idx[None, None, :]) % n])
    if not len(x):
        return s0
    modes = F[n*i+j]  # <i,j|m,n>
    dist = np.abs(x[:, None]-x[None, :])
    propagator = np.exp(1j*dist[..., None]*k)/(1j*v)
    green = np.einsum("pq,pbq,bq->pb", modes, propagator, modes.conj())

    # (I - g P^dagger G_free^+ P) psi_active = incident_active. Emission
    # at either endpoint has the same outward phase as incidence from that
    # endpoint, but its internal bra is conjugated. This matters for complex F.
    left = np.exp(1j*x[:, None]*k)/np.sqrt(v)
    right = np.exp(1j*(n-1-x[:, None])*k)/np.sqrt(v)
    inc = np.hstack((left*modes, right*modes))
    out = np.vstack(((left*modes.conj()).T, (right*modes.conj()).T))
    active = np.linalg.solve(np.eye(len(x))-coupling*green, inc)
    return s0 + (coupling/1j)*out@active
