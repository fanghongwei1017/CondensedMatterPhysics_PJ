"""QWZ model with matrix-structured on-site disorder (CONVENTIONS.md, sections 1, 2 and 4).

    H(k) = sin kx sx + sin ky sy + (m + cos kx + cos ky) sz

    H = sum_r [ c+_r (m sz + V_r D) c_r + ( c+_{r+x} Tx c_r + c+_{r+y} Ty c_r + h.c. ) ]
    Tx = (sz + i sx) / 2,   Ty = (sz + i sy) / 2

Index conventions
    site (x, y) -> i = x * L + y           (square L x L samples only)
    orbital alpha in {0, 1} is innermost   -> row / column index 2 * i + alpha
    Tx is the block H[r + x, r]            (hop from r to r + x)

Disorder
    V_r independent, uniform in [-W/2, W/2]   (W is the FULL width, variance W^2 / 12)
    D in {s0, sz, sx, sy}
"""
import numpy as np
import scipy.sparse as sp

S0 = np.eye(2, dtype=complex)
SX = np.array([[0, 1], [1, 0]], dtype=complex)
SY = np.array([[0, -1j], [1j, 0]], dtype=complex)
SZ = np.array([[1, 0], [0, -1]], dtype=complex)
PAULI = {"s0": S0, "sz": SZ, "sx": SX, "sy": SY}

TX = (SZ + 1j * SX) / 2  # block H[r + x, r]
TY = (SZ + 1j * SY) / 2  # block H[r + y, r];  i * sy = [[0, 1], [-1, 0]] is a real matrix

TRACK_ID = 3  # A = 1, B = 2, C = 3
KIND_ID = {"s0": 0, "sz": 1, "sx": 2, "sy": 3}
KINDS = ("s0", "sz", "sx", "sy")


# ----------------------------------------------------------------------------- seeds
def w_index(W):
    """Index of W on the 0.25 master grid (W = 0 -> 0, 0.25 -> 1, ..., 15 -> 60)."""
    k = int(round(4.0 * W))
    if abs(4.0 * W - k) > 1e-9 or k < 0:
        raise ValueError(f"W = {W} is not a non-negative multiple of 0.25")
    return k


def seed_entropy(kind, W, sample, L):
    """Entropy list for numpy.random.SeedSequence.

    CONVENTIONS.md section 4 fixes the first four entries [track, disorder type, W index, sample].
    The linear size L is appended as a fifth entry so that samples of different sizes are
    statistically independent (with four entries they would share a prefix of the random stream).
    If the team froze a different rule, this function is the only place to change.
    """
    return [TRACK_ID, KIND_ID[kind], w_index(W), int(sample), int(L)]


def disorder(kind, W, sample, L):
    """On-site amplitudes V_r in site order i = x * L + y, uniform in [-W/2, W/2]."""
    if W == 0:
        return np.zeros(L * L)
    rng = np.random.default_rng(np.random.SeedSequence(seed_entropy(kind, W, sample, L)))
    return rng.uniform(-W / 2.0, W / 2.0, size=L * L)


# ----------------------------------------------------------------------------- Hamiltonians
def _shift(L, pbc):
    """Site-space matrix S with S[x + 1, x] = 1 (one step forward along a chain of L sites)."""
    S = sp.diags([np.ones(L - 1)], [-1], shape=(L, L), format="lil")
    if pbc:
        if L < 3:
            raise ValueError("periodic boundaries need L >= 3")
        S[0, L - 1] = 1.0
    return S.tocsr()


def build_sparse(L, m, V, kind, pbc=False):
    """Real-space Hamiltonian as a scipy.sparse CSR matrix of shape (2 L^2, 2 L^2)."""
    V = np.asarray(V, dtype=float)
    if V.shape != (L * L,):
        raise ValueError("V must have length L * L")
    eye = sp.identity(L, format="csr")
    S = _shift(L, pbc)
    Sx = sp.kron(S, eye, format="csr")  # (x, y) -> (x + 1, y):  i -> i + L
    Sy = sp.kron(eye, S, format="csr")  # (x, y) -> (x, y + 1):  i -> i + 1
    H = sp.kron(sp.identity(L * L), m * SZ, format="csr")
    H = H + sp.kron(sp.diags(V), PAULI[kind], format="csr")
    H = H + sp.kron(Sx, TX, format="csr") + sp.kron(Sx.T, TX.conj().T, format="csr")
    H = H + sp.kron(Sy, TY, format="csr") + sp.kron(Sy.T, TY.conj().T, format="csr")
    return H.tocsr()


def build_dense(L, m, V, kind, pbc=False):
    """Real-space Hamiltonian as a dense complex array (Fortran order, ready for LAPACK)."""
    return np.asfortranarray(build_sparse(L, m, V, kind, pbc).toarray())


def build_dense_loops(L, m, V, kind, pbc=False):
    """Slow, explicit construction. Independent of build_sparse; used by the tests only."""
    N = L * L
    H = np.zeros((2 * N, 2 * N), dtype=complex)
    D = PAULI[kind]
    for x in range(L):
        for y in range(L):
            i = x * L + y
            H[2 * i:2 * i + 2, 2 * i:2 * i + 2] += m * SZ + V[i] * D
            for (dx, dy, T) in ((1, 0, TX), (0, 1, TY)):
                x2, y2 = x + dx, y + dy
                if not pbc and (x2 >= L or y2 >= L):
                    continue
                j = (x2 % L) * L + (y2 % L)
                H[2 * j:2 * j + 2, 2 * i:2 * i + 2] += T
                H[2 * i:2 * i + 2, 2 * j:2 * j + 2] += T.conj().T
    return H


# ----------------------------------------------------------------------------- clean model in k space
def bloch_h(kx, ky, m):
    return np.sin(kx) * SX + np.sin(ky) * SY + (m + np.cos(kx) + np.cos(ky)) * SZ


def chern_number_kspace(m, nk=24):
    """Chern number of the occupied (lower) band of the clean model.

    Convention: C = (1 / 2 pi) * integral of F,  F = d_kx A_y - d_ky A_x,  A = i <u| grad_k |u>.
    Evaluated with the gauge-invariant lattice (link-variable) method of Fukui, Hatsugai and Suzuki.
    With this convention the Bianco-Resta marker of tc.marker averages to C in the bulk.
    """
    ks = 2 * np.pi * np.arange(nk) / nk
    u = np.empty((nk, nk, 2), dtype=complex)
    for a, kx in enumerate(ks):
        for b, ky in enumerate(ks):
            _, vec = np.linalg.eigh(bloch_h(kx, ky, m))
            u[a, b] = vec[:, 0]
    ux = np.einsum("abi,abi->ab", u.conj(), np.roll(u, -1, axis=0))  # <u(k)|u(k + dkx)>
    uy = np.einsum("abi,abi->ab", u.conj(), np.roll(u, -1, axis=1))  # <u(k)|u(k + dky)>
    plaq = ux * np.roll(uy, -1, axis=0) * np.roll(ux, -1, axis=1).conj() * uy.conj()
    # <u(k)|u(k + dk)> = exp(-i A dk)  ->  the plaquette phase is -F dk^2
    return -np.angle(plaq).sum() / (2 * np.pi)
