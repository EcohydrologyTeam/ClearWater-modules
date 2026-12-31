"""Di Toro / Cerco / SedFlux two-layer multi-G sediment diagenesis kernel.

S3-1 of the sediment-diagenesis implementation. **Faithful port of the
authoritative Fortran NSM2** (`HEC-RAS-WQ/NSMIISource files/modSedFlux.f90`),
extracted in `design/nsm2_sediment_diagenesis_fortran_extraction.md`.
Every constant/equation cites that extraction (``ext §N``) and the
Fortran line. Anti-transcription discipline (spec §7.4): nothing here
is transcribed from memory or a prior port.

Structure mirrors the Fortran subroutines for auditability and
regression fidelity (Decision #7: Fortran NSM2 -> v3 is the
port-fidelity gate). Names are kept close to the Fortran on purpose;
the v3-descriptive-name convention is set aside for a canonical-model
numeric port so reviewers can line up code against source.

Vectorized over cells with NumPy (the Fortran is per-region scalar;
the iteration/quadratic/2x2 algebra is broadcast across cells).

Two **deliberate, spec-mandated deviations** from the Fortran
(ext §9, spec §4.4/§7.4): neither hard ``stop`` is reproduced —
SOD non-convergence retains the last iterate + flags a diagnostic;
a singular 2x2 falls back rather than aborting.
"""

from __future__ import annotations

from dataclasses import dataclass, field
import numpy as np

ArrayF = np.ndarray

# --- Stoichiometry (ext §1; modSedFlux.f90:261-265) — exact expressions ---
RONDN = 32.0 / 12.0 * 10.0 / 8.0 * 12.0 / 14.0   # g-O2/g-N denitrification
RCDN = 5.0 * 12.0 / (4.0 * 14.0)                 # g-C/g-N denitrification
ROC = 32.0 / 12.0                                # g-O2/g-C carbon decay
RON = 2.0 * 32.0 / 14.0                          # g-O2/g-N nitrification
ROSO4 = 2.0 * 32.0 / 98.0                        # g-O2/g-SO4
TEMPBEN = 10.0                                   # °C benthic-stress crit (:279)


@dataclass
class DiagenesisParameters:
    """Canonical NSM2 defaults (ext §2; ``InitializeSedFlux`` :297-538).

    Scalars broadcast over cells. ``rc20``/``theta`` velocity & rate
    pairs are stored as ``(rc20, theta)`` tuples.
    """

    h2: float = 0.1
    Dd: tuple = (0.0025, 1.08)
    Dp: tuple = (0.00006, 1.117)
    KsDp: float = 4.0
    POCr: float = 0.1
    res: float = 0.001          # SOD rel-error tol (percent; :1426)
    maxit: int = 500
    kst: float = 0.03
    SO4_fresh: float = 2.0
    focm2: float = 0.4
    delta_kpo41: float = 20.0
    DOcr: float = 2.0
    KsOxch: float = 0.1
    KSh2s: float = 4.0
    vnh41: tuple = (0.1313, 1.123)
    KsOxna1: float = 0.37
    KsNh4: float = 0.728
    vno31: tuple = (0.1, 1.08)
    vch41: tuple = (0.7, 1.079)
    vh2sd: tuple = (0.2, 1.079)
    vh2sp: tuple = (0.4, 1.079)
    Css1: float = 0.5
    FLPON1: float = 0.8
    FLPOP1: float = 0.8
    FLPOC1: float = 0.8
    FRPON1: float = 0.15
    FRPON2: float = 0.35
    FRPOP1: float = 0.15
    FRPOP2: float = 0.35
    FRPOC1: float = 0.15
    FRPOC2: float = 0.35
    FAP1: float = 0.6
    FAP2: float = 0.2
    FCBOD1: float = 0.6
    FCBOD2: float = 0.2
    FAB1: float = 0.6
    FAB2: float = 0.2
    KPONG1: tuple = (0.035, 1.1)
    KPONG2: tuple = (0.0018, 1.15)
    KPOPG1: tuple = (0.035, 1.1)
    KPOPG2: tuple = (0.0018, 1.15)
    KPOCG1: tuple = (0.035, 1.1)
    KPOCG2: tuple = (0.0018, 1.15)
    vno32: tuple = (0.25, 1.08)
    kdnh42: float = 1.0
    kdh2s2: float = 100.0
    kdpo42: float = 20.0
    KsSO4: float = 1.08
    vb: float = 0.0025 / 365.0  # m/d; burial velocity, 0.0025 m/yr converted
                                # as in modSedFlux.f90:688 (ext §2)
    Css2: float = 0.5
    KBSi2: tuple = (0.5, 1.1)
    delta_kdsi1: float = 20.0
    kdsi2: float = 100.0
    # Integer options (ext §2; :494-504)
    SedFlux_solution_option: int = 1   # 1 steady, 2 unsteady
    methane_solution_option: int = 1   # 1 analytical, 2 numerical
    CarbonDiagenesis_split_option: int = 1  # 1 half-sat, 2 SO4-depth
    n_sed_substep: int = 1      # Decision #2: reserved internal G-pool
                                # sub-cycle for the unsteady (opt 2)
                                # transient; default 1 = single
                                # backward-Euler step (exact no-op vs
                                # S3-1; Tier-2 parity preserved). Only
                                # the slow G-pools sub-cycle; the fast
                                # porewater stays implicit on the full
                                # coupling sub-step as Di Toro does (spec §5).
    fdp: float = 1.0            # dissolved-P fraction of overlying TIP (modGlobalParam)


@dataclass
class DiagenesisState:
    """Persistent, hotstart-bearing bed state (ext §8; spec §4.1/§6).

    All arrays shaped ``(n_cells,)``. Layer-1/2 solute pairs + the
    layer-2 G1/G2/G3 particulate pools. ``to_attrs``/``from_attrs``
    serialize for the v3 hotstart contract.
    """

    POC2: ArrayF  # (3, n) G1/G2/G3
    PON2: ArrayF
    POP2: ArrayF
    NH41: ArrayF
    NH42: ArrayF
    NO31: ArrayF
    NO32: ArrayF
    CH41: ArrayF
    CH42: ArrayF
    SO41: ArrayF
    SO42: ArrayF
    TH2S1: ArrayF
    TH2S2: ArrayF
    DIC1: ArrayF
    DIC2: ArrayF
    TIP1: ArrayF
    TIP2: ArrayF
    DSi1: ArrayF
    DSi2: ArrayF
    BSi2: ArrayF
    HSO4: ArrayF
    ST: ArrayF       # benthic stress (ext §6.3; active simplified form, D-F2)
    BFORmax: ArrayF
    SOD: ArrayF      # last-converged SOD (iteration warm start)

    @classmethod
    def zeros(cls, n: int) -> "DiagenesisState":
        z = lambda: np.zeros(n, dtype=np.float64)  # noqa: E731
        g = lambda: np.zeros((3, n), dtype=np.float64)  # noqa: E731
        return cls(
            POC2=g(), PON2=g(), POP2=g(),
            NH41=z(), NH42=z(), NO31=z(), NO32=z(),
            CH41=z(), CH42=z(), SO41=z(), SO42=z(),
            TH2S1=z(), TH2S2=z(), DIC1=z(), DIC2=z(),
            TIP1=z(), TIP2=z(), DSi1=z(), DSi2=z(), BSi2=z(),
            HSO4=z(), ST=z(), BFORmax=z(), SOD=z(),
        )

    def to_attrs(self) -> dict:
        return {k: np.asarray(v).tolist() for k, v in self.__dict__.items()}

    @classmethod
    def from_attrs(cls, attrs: dict) -> "DiagenesisState":
        return cls(**{k: np.asarray(v, dtype=np.float64) for k, v in attrs.items()})


@dataclass
class DiagenesisFluxes:
    """Sediment-water fluxes (ext §7). Units per NSM2 (D-F1):
    JNH4/JNO3 g-N/m²/d; JDIP g-P/m²/d; JDIC g-C/m²/d; SOD g-O2/m²/d
    (DO sink); **JCH4/JH2S/JSO4 g-O2/m²/d (O2-equivalents)**;
    JDSi g-Si/m²/d. JCH4g = gas/ebullition loss (g-O2/m²/d, surfaced
    not consumed — Decision #6 aqueous-first)."""

    SOD: ArrayF
    JNH4: ArrayF
    JNO3: ArrayF
    JDIP: ArrayF
    JDIC: ArrayF
    JCH4: ArrayF
    JH2S: ArrayF
    JSO4: ArrayF
    JDSi: ArrayF
    JCH4g: ArrayF
    sod_not_converged: ArrayF = None   # bool mask (deviation #1 diagnostic)
    singular_fallback: ArrayF = None   # bool mask (deviation #2 diagnostic)


def _arr(x, n):
    return np.broadcast_to(np.asarray(x, dtype=np.float64), (n,)).copy()


def _matrix_solution(a11, a12, b1, a21, a22, b2):
    """Vectorized 2x2 Cramer (ext §7; modSedFlux.f90:1618-1628).

    **Deviation #2 (spec §4.4/§7.4):** the Fortran ``stop`` on a
    singular matrix is NOT reproduced. Cells with ``|det|`` at/near
    zero fall back to ``x1=x2=0`` and are flagged; the run continues.
    """
    det = a11 * a22 - a12 * a21
    singular = ~np.isfinite(det) | (np.abs(det) < 1.0e-30)
    safe = np.where(singular, 1.0, det)
    x1 = np.where(singular, 0.0, (a22 * b1 - a12 * b2) / safe)
    x2 = np.where(singular, 0.0, (a11 * b2 - a21 * b1) / safe)
    return x1, x2, singular


def _tc_standard(pair, T):
    """Standard Arrhenius (ext §3; modDLL Arrhenius_TempCorrection)."""
    rc20, theta = pair
    return rc20 * theta ** (T - 20.0)


def _tc_velocity(pair, T):
    """Reaction-velocity sqrt-Arrhenius (ext §3; :911-915). The /2
    exponent is load-bearing (terms enter squared)."""
    rc20, theta = pair
    return rc20 * theta ** ((T - 20.0) / 2.0)


def step(
    *,
    params: DiagenesisParameters,
    state: DiagenesisState,
    dt_days: float,
    t_days: float,
    TsedC: ArrayF,
    depth: ArrayF,
    Salinity: ArrayF,
    DOX: ArrayF,
    # overlying-water concentrations (previous sub-step; spec §6/R7)
    NH4: ArrayF,
    NO3: ArrayF,
    TIP: ArrayF,
    DIC: ArrayF,
    CH4: ArrayF,
    H2S: ArrayF,
    DSi: ArrayF = None,
    # depositional fluxes by reactivity class (ext §4; g/m²/d) — the
    # R6-resolved JPOC/JPON/JPOP routing is the caller's responsibility
    # (computed in the provider from settling x split fractions); the
    # kernel consumes the already-routed (3,n) arrays.
    JPOC: ArrayF,
    JPON: ArrayF,
    JPOP: ArrayF,
    JBSi: ArrayF = None,
    use_Si: bool = False,
    use_CH4: bool = True,
    use_HxS: bool = True,
) -> DiagenesisFluxes:
    """One diagenesis sub-step. Mirrors ``ComputeSedFluxKinetics``
    order (ext §8): temp-correction -> SedimentPOM -> ComputeSOD ->
    SedimentReaction. ``state`` is mutated in place (persistent bed
    pools); fluxes are returned.

    Decision #2: ``dt_days`` is the model operator-split sub-step;
    ``SedFlux_solution_option==2`` is the transport-synchronized
    transient mode, ``==1`` the canonical algebraic steady state.
    """
    n = np.asarray(TsedC).shape[0] if np.ndim(TsedC) else 1
    P = params
    opt = P.SedFlux_solution_option
    h2 = P.h2
    vb = P.vb
    DOX = np.maximum(_arr(DOX, n), 0.01)   # DO floor (ext §8; :1636)
    TsedC = _arr(TsedC, n)
    depth = _arr(depth, n)

    # --- Temperature correction (ext §3) ---
    Dd_tc = _tc_standard(P.Dd, TsedC)
    Dp_tc = _tc_standard(P.Dp, TsedC)
    vnh41_tc = _tc_velocity(P.vnh41, TsedC)
    vno31_tc = _tc_velocity(P.vno31, TsedC)
    vch41_tc = _tc_velocity(P.vch41, TsedC)
    vh2sd_tc = _tc_velocity(P.vh2sd, TsedC)
    vh2sp_tc = _tc_velocity(P.vh2sp, TsedC)
    KPOC_tc = np.stack([_tc_standard(P.KPOCG1, TsedC),
                        _tc_standard(P.KPOCG2, TsedC), np.zeros(n)])
    KPON_tc = np.stack([_tc_standard(P.KPONG1, TsedC),
                        _tc_standard(P.KPONG2, TsedC), np.zeros(n)])
    KPOP_tc = np.stack([_tc_standard(P.KPOPG1, TsedC),
                        _tc_standard(P.KPOPG2, TsedC), np.zeros(n)])
    vno32_tc = _tc_standard(P.vno32, TsedC)

    # --- SedimentPOM: G-pool solve & diagenesis flux (ext §5; :993-1019) ---
    if opt == 1:
        for i in range(3):
            state.POC2[i] = JPOC[i] / (KPOC_tc[i] * h2 + vb)
            state.PON2[i] = JPON[i] / (KPON_tc[i] * h2 + vb)
            state.POP2[i] = JPOP[i] / (KPOP_tc[i] * h2 + vb)
    else:
        # Decision #2 / spec §5: advance the slow G-pools as genuine
        # backward-Euler ODEs over the operator-split sub-step. Reserved
        # internal sub-cycle ``n_sed_substep`` (default 1 -> a single
        # step, bit-identical to S3-1). Forcing JPO* is the call-level
        # deposition, held constant across sub-steps (correct under
        # operator splitting). The fast porewater (below) stays implicit
        # on the full coupling sub-step exactly as Di Toro does.
        nsub = max(1, int(P.n_sed_substep))
        dt_sub = dt_days / nsub
        for _ in range(nsub):
            for i in range(3):
                state.POC2[i] = (JPOC[i] + state.POC2[i] * h2 / dt_sub) / (
                    h2 / dt_sub + KPOC_tc[i] * h2 + vb)
                state.PON2[i] = (JPON[i] + state.PON2[i] * h2 / dt_sub) / (
                    h2 / dt_sub + KPON_tc[i] * h2 + vb)
                state.POP2[i] = (JPOP[i] + state.POP2[i] * h2 / dt_sub) / (
                    h2 / dt_sub + KPOP_tc[i] * h2 + vb)
    for arr in (state.POC2, state.PON2, state.POP2):
        np.nan_to_num(arr, copy=False)
        np.maximum(arr, 0.0, out=arr)
    JC = KPOC_tc[0] * h2 * state.POC2[0] + KPOC_tc[1] * h2 * state.POC2[1]
    JN = KPON_tc[0] * h2 * state.PON2[0] + KPON_tc[1] * h2 * state.PON2[1]
    JP = KPOP_tc[0] * h2 * state.POP2[0] + KPOP_tc[1] * h2 * state.POP2[1]

    # --- ComputeSOD (ext §6; :1047-1436) ---
    SOD = JC * 32.0 / 12.0 + 1.714 * JN
    if opt == 1:
        w12 = Dp_tc / (0.5 * h2)
    else:
        w12 = Dp_tc / (0.5 * h2) * state.POC2[0] / (1000.0 * P.POCr * P.Css2)
    w12 = np.nan_to_num(w12)

    # Benthic stress ST (ext §6.3; D-F2 active simplified form, :1084-1091)
    if opt == 1:
        state.ST[:] = 0.0
    else:
        cold = TsedC < TEMPBEN
        B_cold = P.KsDp / (P.KsDp + DOX)
        state.BFORmax = np.where(cold, 0.0,
                                 np.maximum(state.BFORmax, P.KsDp / (P.KsDp + DOX)))
        B = np.where(cold, B_cold, state.BFORmax)
        state.ST = (state.ST + dt_days * B) / (1.0 + P.kst * dt_days)
        np.nan_to_num(state.ST, copy=False)
    w12 = np.maximum(w12 * (1.0 - P.kst * state.ST), 0.0)
    KL12 = Dd_tc / (0.5 * h2)
    KL12 = np.nan_to_num(KL12)
    KL01 = SOD / DOX
    KL01 = np.where(~np.isfinite(KL01) | (KL01 == 0.0), 1.0e-8, KL01)

    # Partition fractions (ext §6.5)
    fd1 = 1.0 / (1.0 + P.Css1 * P.kdnh42)
    fd2 = 1.0 / (1.0 + P.Css2 * P.kdnh42)
    fp1, fp2 = 1.0 - fd1, 1.0 - fd2
    TNH41 = state.NH41 / fd1
    TNH42 = state.NH42 / fd2
    FOxna = DOX / (P.KsOxna1 * 2.0 + DOX)
    FOxna = np.nan_to_num(FOxna)
    con_nit = vnh41_tc * vnh41_tc * FOxna * fd1

    a12_TNH4 = -w12 * fp2 - KL12 * fd2
    a21_TNH4 = -w12 * fp1 - KL12 * fd1 - vb
    if opt == 1:
        a22_TNH4 = -a12_TNH4 + vb
        b2_TNH4 = JN
    else:
        a22_TNH4 = -a12_TNH4 + vb + h2 / dt_days
        b2_TNH4 = JN + h2 * TNH42 / dt_days
    a12_NO3 = -KL12
    a21_NO3 = -KL12
    if opt == 1:
        a22_NO3 = KL12 + vno32_tc
        b2_NO3 = np.zeros(n)
    else:
        a22_NO3 = KL12 + vno32_tc + h2 / dt_days
        b2_NO3 = h2 * state.NO32 / dt_days

    # Overlying SO4 (ext §6.6; :1136-1142)
    Salinity = _arr(Salinity, n)
    SO4 = np.where(Salinity > 0.01,
                   (20.0 + 27.0 / 190.0 * 607.445 * Salinity) * ROSO4,
                   P.SO4_fresh)

    fds1 = 1.0 / (1.0 + P.Css1 * P.kdh2s2)
    fds2 = 1.0 / (1.0 + P.Css2 * P.kdh2s2)
    fps1, fps2 = 1.0 - fds1, 1.0 - fds2
    con_sox = (vh2sd_tc * vh2sd_tc * fds1 + vh2sp_tc * vh2sp_tc * fps1) \
        * DOX / 2.0 / P.KSh2s
    con_sox = np.where(np.isfinite(con_sox), con_sox,
                       vh2sd_tc * vh2sd_tc * fds1 + vh2sp_tc * vh2sp_tc * fps1)

    a12_TH2S = -w12 * fps2 - KL12 * fds2
    a21_TH2S = -w12 * fps1 - KL12 * fds1 - vb
    if opt == 1:
        a22_TH2S = -a12_TH2S + vb
    else:
        a22_TH2S = -a12_TH2S + vb + h2 / dt_days
    a12_SO4 = -KL12
    a21_SO4 = KL12
    a22_SO4 = -KL12 if opt == 1 else -KL12 - h2 / dt_days

    CH4s = 100.0 * (1.0 + depth / 10.0) * 1.024 ** (20.0 - TsedC)
    FOxch = DOX / (P.KsOxch * 2.0 + DOX)
    FOxch = np.nan_to_num(FOxch)
    con_cox = vch41_tc * vch41_tc * FOxch
    a12_CH4 = -KL12
    a21_CH4 = -KL12
    a22_CH4 = KL12 if opt == 1 else KL12 + h2 / dt_days

    SO42_prev = state.SO42.copy()
    TH2S2_prev = state.TH2S2.copy()
    CH42_prev = state.CH42.copy()

    split = P.CarbonDiagenesis_split_option
    msol = P.methane_solution_option
    singular_any = np.zeros(n, dtype=bool)
    not_conv = np.ones(n, dtype=bool)
    CSOD_CH4 = np.zeros(n)
    CSOD_H2S = np.zeros(n)
    CSODmax = np.zeros(n)
    JCc_CH4 = np.zeros(n)
    JCc = np.full(n, 1.0e-10)
    FNH4 = np.ones(n)

    for _ in range(int(P.maxit)):
        FNH4 = np.where(P.KsNh4 > 0.0,
                        P.KsNh4 / (P.KsNh4 + fd1 * TNH41), 1.0)
        a11 = -a21_TNH4 + con_nit * FNH4 / KL01 + KL01 * fd1
        b1 = KL01 * NH4
        TNH41, TNH42, s = _matrix_solution(a11, a12_TNH4, b1,
                                           a21_TNH4, a22_TNH4, b2_TNH4)
        singular_any |= s
        TNH41 = np.maximum(TNH41, 0.0)
        TNH42 = np.maximum(TNH42, 0.0)

        a11 = -a21_NO3 + vno31_tc * vno31_tc / KL01 + KL01
        b1 = con_nit * FNH4 / KL01 * TNH41 + KL01 * NO3
        NO31, NO32, s = _matrix_solution(a11, a12_NO3, b1,
                                         a21_NO3, a22_NO3, b2_NO3)
        singular_any |= s
        NO31 = np.maximum(NO31, 0.0)
        NO32 = np.maximum(NO32, 0.0)

        JC_dn = RONDN * (vno31_tc * vno31_tc / KL01 * NO31 + vno32_tc * NO32)
        JCc = np.maximum(ROC * JC - JC_dn, 1.0e-10)

        if split == 1:
            HSO4 = np.sqrt(2.0 * Dd_tc * SO4 * h2 / JCc)
            HSO4 = np.minimum(HSO4, h2)
            KL12SO4 = np.where(HSO4 == 0.0, 1.0, Dd_tc / (0.5 * np.where(HSO4 == 0.0, 1.0, HSO4)))
            bx1 = KL01 * SO4
            bx3 = KL01 * H2S
            ad11 = -KL01 - KL12SO4
            ad12 = KL12SO4
            ad13 = con_sox / KL01
            ad33 = -vb - fps1 * w12 - fds1 * KL01 - fds1 * KL12SO4 - con_sox / KL01
            ad34 = w12 * fps2 + KL12SO4 * fds2
            ad21 = KL12SO4
            ad43 = vb + fps1 * w12 + fds1 * KL12SO4
            if opt == 1:
                ad22 = -KL12SO4
                bx2 = np.zeros(n)
                ad44 = -vb - KL12SO4 * fds2 - w12 * fps2
                bx4 = np.zeros(n)
            else:
                ad22 = -KL12SO4 - h2 / dt_days
                bx2 = h2 * SO42_prev / dt_days
                ad44 = -vb - KL12SO4 * fds2 - w12 * fps2 - h2 / dt_days
                bx4 = h2 * TH2S2_prev / dt_days
            g2 = ((bx1 * ad33 - ad13 * bx3) * ad44 - bx1 * ad34 * ad43) \
                / (ad13 * ad34) + bx4
            g1 = g2 + bx2
            h21 = ad11 * (ad33 * ad44 - ad34 * ad43) / (ad13 * ad34)
            h22 = ad12 * (ad33 * ad44 - ad34 * ad43) / (ad13 * ad34)
            h11 = h21 + ad21
            h12 = h22 + ad22
            ra0 = (h11 * g2 - h21 * g1) * P.KsSO4
            ra1 = h11 * g2 - h21 * g1 + (h11 * h22 - h12 * h21) * P.KsSO4 + h11 * JCc
            ra2 = h11 * h22 - h12 * h21
            sn1 = np.where(ra1 <= 0.0, -1.0, 1.0)
            disc = (-ra1 - sn1 * np.sqrt(np.maximum(ra1 * ra1 - 4.0 * ra2 * ra0, 0.0))) / 2.0
            r1 = np.where(disc != 0.0, disc / np.where(disc == 0.0, 1.0, ra2),
                          np.where(ra2 == 0.0, -ra0 / ra1, -ra1 / ra2))
            r2 = np.where(disc != 0.0, ra0 / np.where(disc == 0.0, 1.0, disc),
                          np.where(ra2 == 0.0, -ra0 / ra1, 0.0))
            SO42 = np.where(r1 < 0.0, r2, r1)
            SO41 = -(g1 + h12 * SO42) / h11
            TH2S1 = -(bx1 + ad11 * SO41 + ad12 * SO42) / ad13
            TH2S2 = -(bx3 + ad33 * TH2S1) / ad34
            CSOD_H2S = con_sox / KL01 * TH2S1
            JCc_CH4 = JCc * P.KsSO4 / (SO42 + P.KsSO4)
            state.SO42, state.TH2S2 = SO42, TH2S2
            state.TH2S1, state.SO41 = TH2S1, SO41
        else:
            # SO4-depth split (ext §6; :1320-1389)
            if opt == 1:
                ra2 = 2.0 * KL01 * JCc / h2
                ra1 = 2.0 * Dd_tc * JCc / h2
                ra0 = -2.0 * Dd_tc * (KL01 * SO4 + con_sox / KL01 * state.TH2S1)
            else:
                ra2 = 2.0 * KL01 * JCc / h2 + (KL01 * SO4 + con_sox / KL01 * state.TH2S1) / dt_days
                ra1 = 2.0 * Dd_tc * JCc / h2 - 2.0 * KL01 * state.HSO4 * SO42_prev / dt_days
                ra0 = -2.0 * Dd_tc * (KL01 * SO4 + con_sox / KL01 * state.TH2S1
                                      + state.HSO4 * SO42_prev / dt_days)
            HSO4 = (-ra1 + np.sqrt(np.maximum(ra1 * ra1 - 4.0 * ra2 * ra0, 0.0))) / 2.0 / ra2
            HSO4 = np.where(SO4 <= 0.1, 0.0, np.minimum(HSO4, h2))
            a11 = -a21_TH2S + con_sox / KL01 + KL01 * fds1
            b1 = KL01 * H2S
            b2 = JCc * HSO4 / h2 + (0.0 if opt == 1 else TH2S2_prev * h2 / dt_days)
            TH2S1, TH2S2, s = _matrix_solution(a11, a12_TH2S, b1,
                                               a21_TH2S, a22_TH2S, b2)
            singular_any |= s
            TH2S1 = np.maximum(TH2S1, 0.0)
            TH2S2 = np.maximum(TH2S2, 0.0)
            CSOD_H2S = con_sox / KL01 * TH2S1
            JCc_CH4 = JCc * (h2 - HSO4) / h2
            state.HSO4, state.TH2S1, state.TH2S2 = HSO4, TH2S1, TH2S2

        # CH4 (ext §6; :1394-1420)
        if msol == 1:
            CSODmax = np.minimum(np.sqrt(2.0 * KL12 * CH4s * JCc_CH4), JCc_CH4)
            x = vch41_tc / KL01
            CSOD_CH4 = np.where(x < 100.0,
                                CSODmax * (1.0 - 2.0 / (np.exp(np.minimum(x, 100.0))
                                                        + np.exp(-np.minimum(x, 100.0)))),
                                CSODmax)
        else:
            a11 = KL12 + con_cox / KL01 + KL01
            b1 = KL01 * CH4
            b2 = JCc_CH4 + (0.0 if opt == 1 else CH42_prev * h2 / dt_days)
            CH41, CH42, s = _matrix_solution(a11, a12_CH4, b1,
                                             a21_CH4, a22_CH4, b2)
            singular_any |= s
            over = CH42 > CH4s
            CH42 = np.where(over, CH4s, CH42)
            CH41 = np.where(over, (b1 - a12_CH4 * CH42) / a11, CH41)
            CH41 = np.maximum(CH41, 0.0)
            CH42 = np.maximum(CH42, 0.0)
            CSOD_CH4 = con_cox / KL01 * CH41
            state.CH41, state.CH42 = CH41, CH42

        NSOD = RON * con_nit * FNH4 / KL01 * TNH41
        SOD_old = SOD
        SOD = (CSOD_CH4 + CSOD_H2S + NSOD + SOD) / 2.0
        conv = np.abs(SOD - SOD_old) / np.where(SOD == 0.0, 1.0e-30, SOD) * 100.0 < P.res
        not_conv = ~conv
        KL01 = SOD / DOX
        KL01 = np.where(~np.isfinite(KL01) | (KL01 == 0.0), 1.0e-8, KL01)
        if not not_conv.any():
            break
    # Deviation #1 (spec §4.4/§7.4): NO hard stop. ``not_conv`` cells
    # keep their last SOD iterate and are flagged.

    state.NH41[:], state.NH42[:] = fd1 * TNH41, fd2 * TNH42
    state.NO31[:], state.NO32[:] = NO31, NO32
    state.SOD[:] = SOD

    # --- SedimentReaction: flux assembly (ext §7; :1440-1614) ---
    KL01 = SOD / DOX
    JNH4 = KL01 * (state.NH41 - NH4)
    JNO3 = KL01 * (state.NO31 - NO3)
    JSO4 = KL01 * (state.SO41 - SO4)
    H2S1 = fds1 * state.TH2S1
    JH2S = KL01 * (H2S1 - H2S)
    if msol == 1:
        CH41_Oxidation = CSOD_CH4
        JCH4 = CSODmax - CSOD_CH4
        JCH4g = JCc_CH4 - CSODmax
    else:
        CH41_Oxidation = con_cox / KL01 * state.CH41
        JCH4 = KL01 * (state.CH41 - CH4)
        JCH4g = np.where(state.CH42 >= CH4s,
                         JCc_CH4 - JCH4 - CH41_Oxidation
                         - (state.CH42 - CH42_prev) / dt_days * h2, 0.0)
    if not use_CH4:
        JCH4 = np.zeros(n)
        JCH4g = np.zeros(n)

    NO31_Denit = vno31_tc * vno31_tc / KL01 * state.NO31
    NO32_Denit = vno32_tc * state.NO32
    JCc_SO4 = (JCc * state.SO42 / (state.SO42 + P.KsSO4)) if split == 1 \
        else (JCc * state.HSO4 / h2)
    a11 = KL01 + KL12
    a12 = -KL12
    b1 = KL01 * DIC * 12000.0 + CH41_Oxidation / 2.0 / ROC + RCDN * NO31_Denit
    a21 = -KL12
    if opt == 1:
        a22 = KL12
        b2 = (JCc_CH4 / 2.0 + JCc_SO4) / ROC + RCDN * NO32_Denit
    else:
        a22 = KL12 + h2 / dt_days
        b2 = (JCc_CH4 / 2.0 + JCc_SO4) / ROC + RCDN * NO32_Denit \
            + state.DIC2 * h2 / dt_days
    DIC1, DIC2, s = _matrix_solution(a11, a12, b1, a21, a22, b2)
    singular_any |= s
    state.DIC1[:] = np.maximum(DIC1, 0.0)
    state.DIC2[:] = np.maximum(DIC2, 0.0)
    JDIC = KL01 * (state.DIC1 - DIC * 12000.0)

    # Oxic-P trap (ext §7; :1533-1537)
    kdpo41 = np.where(DOX >= P.DOcr, P.kdpo42 * P.delta_kpo41,
                      P.kdpo42 * P.delta_kpo41 ** (DOX / P.DOcr))
    fd1p = 1.0 / (1.0 + P.Css1 * kdpo41)
    fd2p = 1.0 / (1.0 + P.Css2 * P.kdpo42)
    fp1p, fp2p = 1.0 - fd1p, 1.0 - fd2p
    a21 = -w12 * fp1p - KL12 * fd1p - vb
    a11 = -a21 + KL01 * fd1p
    a12 = -w12 * fp2p - KL12 * fd2p
    b1 = KL01 * P.fdp * TIP
    if opt == 1:
        a22 = -a12 + vb
        b2 = JP + TIP * (1.0 - P.fdp) * P.kdpo42 * 0.0  # vs term: see note
    else:
        a22 = -a12 + vb + h2 / dt_days
        b2 = JP + state.TIP2 * h2 / dt_days
    # NOTE: Fortran b2 uses ``TIP*(1-fdp)*vs`` (vs = TIP settling
    # velocity, modGlobalParam). The provider supplies the settled-PIP
    # flux as part of JP routing or via ``pip02_settling``; wired in
    # the provider (S3-1 provider layer), kept explicit there to keep
    # this kernel's inputs the ext §4 routed fluxes only.
    TIP1, TIP2, s = _matrix_solution(a11, a12, b1, a21, a22, b2)
    singular_any |= s
    state.TIP1[:] = np.maximum(TIP1, 0.0)
    state.TIP2[:] = np.maximum(TIP2, 0.0)
    DIP1 = state.TIP1 * fd1p
    JDIP = KL01 * (DIP1 - P.fdp * TIP)

    JDSi = np.zeros(n)
    if use_Si and DSi is not None:
        kdsi1 = np.where(DOX >= P.DOcr, P.kdsi2 * P.delta_kdsi1,
                         P.kdsi2 * P.delta_kdsi1 ** (DOX / P.DOcr))
        fdsi1 = 1.0 / (1.0 + P.Css1 * kdsi1)
        fdsi2 = 1.0 / (1.0 + P.Css2 * P.kdsi2)
        fpsi1, fpsi2 = 1.0 - fdsi1, 1.0 - fdsi2
        a21 = -w12 * fpsi1 - KL12 * fdsi1 - vb
        a11 = -a21 + KL01 * fdsi1
        a12 = -w12 * fpsi2 - KL12 * fdsi2
        b1 = KL01 * DSi
        if opt == 1:
            a22 = -a12 + vb
            b2 = np.zeros(n)
        else:
            a22 = h2 / dt_days - a12 + vb
            b2 = h2 / dt_days * (state.DSi2 / np.maximum(fdsi2, 1e-30))
        Si1, Si2, s = _matrix_solution(a11, a12, b1, a21, a22, b2)
        singular_any |= s
        state.DSi1[:] = np.maximum(Si1, 0.0) * fdsi1
        state.DSi2[:] = np.maximum(Si2, 0.0) * fdsi2
        JDSi = KL01 * (state.DSi1 - DSi)

    return DiagenesisFluxes(
        SOD=SOD, JNH4=JNH4, JNO3=JNO3, JDIP=JDIP, JDIC=JDIC,
        JCH4=JCH4, JH2S=JH2S, JSO4=JSO4, JDSi=JDSi, JCH4g=JCH4g,
        sod_not_converged=not_conv, singular_fallback=singular_any,
    )


def pom2_diagnostic(state: DiagenesisState, focm2: float) -> ArrayF:
    """POM2 = (POC2_G1+POC2_G2+POC2_G3)/focm2 (ext §8; :1741).

    Decision #1 (parallel): read-only derived diagnostic, mechanistic
    mode only.
    """
    return state.POC2.sum(axis=0) / focm2
