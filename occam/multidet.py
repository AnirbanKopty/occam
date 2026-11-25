"""Multi-detector OCCAM: rho_multi-det of two events seen by several detectors (paper Eq. 18).

Every detector pair ``(k, l)``, with ``k`` from event A's detectors and ``l`` from event B's (``k = l`` included), is
one OCCAM term (``occam.core.occam_term``). The terms are combined as

    rho_multidet = sum_kl C_kl / sum_kl C_bar_kl,

so each term is weighted by ``C_bar = rho_bar_CC^2``. Per term the louder strain (by SNR) is side 1 and gives the
template power; which event is louder can differ between terms.
"""
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, field

from pycbc.types import FrequencySeries, TimeSeries

from .core import FDStrain, Tau, TermResult, _chop_strain_fd, _occam_term, order_by_snr
from .preprocess import preprocess

__all__ = ["DetectorStrain", "Event", "DetectorTerm", "OccamResult", "detector_pairs", "correlate"]


@dataclass(frozen=True)
class DetectorStrain:
    """One event's data in one detector."""
    strain: TimeSeries
    t_coa: float                  # merger time (GPS) in this detector
    psd: FrequencySeries
    snr: float                    # matched-filter SNR in this detector


@dataclass(frozen=True)
class Event:
    """One event: its strains per detector, and its template inputs (shared by all detectors).

    ``tau_minus`` and ``tau_plus`` may be None if the event is only used with ``chop=False``.
    """
    strains: dict[str, DetectorStrain]
    h_power: FrequencySeries
    tau_minus: float | None = None
    tau_plus: float | None = None
    name: str = ""

    @classmethod
    def from_template(cls, strains: Mapping[str, DetectorStrain], mass1: float, mass2: float, *, spin1z: float = 0.0,
                      spin2z: float = 0.0, approximant: str = "IMRPhenomD", f_lower: float, qnm_factor: float = 10,
                      name: str = "") -> "Event":
        """Event with ``tau_minus``, ``tau_plus`` and ``h_power`` from ``occam.preprocess`` on the strains' grid."""
        if not strains:
            raise ValueError("an event needs at least one strain")
        strain = next(iter(strains.values())).strain
        tmpl = preprocess(mass1, mass2, spin1z=spin1z, spin2z=spin2z, approximant=approximant, f_lower=f_lower,
                          delta_t=strain.delta_t, duration=len(strain) * strain.delta_t, qnm_factor=qnm_factor)
        return cls(strains=dict(strains), h_power=tmpl.h_power, tau_minus=tmpl.tau_minus, tau_plus=tmpl.tau_plus,
                   name=name)

    @property
    def tau(self) -> Tau | None:
        return None if self.tau_minus is None or self.tau_plus is None else (self.tau_minus, self.tau_plus)


@dataclass(frozen=True)
class DetectorTerm:
    """One term: strain A in ``ifo_a`` with strain B in ``ifo_b``. ``swapped`` is True when B was the louder."""
    ifo_a: str
    ifo_b: str
    swapped: bool
    result: TermResult


@dataclass(frozen=True)
class OccamResult:
    """All terms of a pair of events and their combination."""
    terms: list[DetectorTerm] = field(default_factory=list)
    o_sky: float | None = None

    @property
    def C_sum(self) -> float:
        return sum(t.result.C for t in self.terms)

    @property
    def C_bar_sum(self) -> float:
        return sum(t.result.C_bar for t in self.terms)

    @property
    def rho_multidet(self) -> float:
        """Eq. 18: ``sum C / sum C_bar`` over the terms."""
        return self.C_sum / self.C_bar_sum

    @property
    def rho_multidet_sky(self) -> float | None:
        """``rho_multidet * O_sky``, or None without a sky overlap."""
        return None if self.o_sky is None else self.rho_multidet * self.o_sky

    def term(self, pair: str) -> DetectorTerm:
        """The term of a detector pair ``"IFO_A:IFO_B"`` (``IFO_A`` of event A with ``IFO_B`` of event B)."""
        ifo_a, sep, ifo_b = pair.partition(":")
        if not sep:
            raise ValueError(f"pair must be 'IFO_A:IFO_B', got {pair!r}")
        for t in self.terms:
            if (t.ifo_a, t.ifo_b) == (ifo_a, ifo_b):
                return t
        raise KeyError(f"no term {pair!r}")

    def rho_cc(self, pair: str) -> float:
        """The rho_cc of a detector pair ``"IFO_A:IFO_B"`` (``IFO_A`` of event A with ``IFO_B`` of event B)."""
        return self.term(pair).result.rho_hat


def detector_pairs(ifos_a: Iterable[str], ifos_b: Iterable[str],
                   pairs: str | Sequence[str] = "all") -> list[tuple[str, str]]:
    """Detector pairs ``(ifo_a, ifo_b)`` to correlate.

    ``pairs``: ``"all"`` (every A detector with every B detector, in the given order), ``"same"`` (``k = l`` only, for
    detectors both events have), or a list of ``"IFO_A:IFO_B"`` strings.
    """
    ifos_a, ifos_b = list(ifos_a), list(ifos_b)
    if pairs == "all":
        out = [(a, b) for a in ifos_a for b in ifos_b]
    elif pairs == "same":
        out = [(a, a) for a in ifos_a if a in ifos_b]
    elif isinstance(pairs, str):
        raise ValueError(f"pairs must be 'all', 'same' or a list of 'IFO_A:IFO_B', got {pairs!r}")
    else:
        out = []
        for p in pairs:
            a, sep, b = p.partition(":")
            if not sep or a not in ifos_a or b not in ifos_b:
                raise ValueError(f"bad detector pair {p!r}: need 'IFO_A:IFO_B' with IFO_A in {ifos_a} and IFO_B in "
                                 f"{ifos_b}")
            out.append((a, b))
    if not out:
        raise ValueError(f"no detector pairs for {ifos_a} and {ifos_b} with pairs={pairs!r}")
    return out


def correlate(event_a: Event, event_b: Event, pairs: str | Sequence[str] = "all", o_sky: float | None = None, *,
              f_lower: float, f_upper: float | None = None, chop: bool = True) -> OccamResult:
    """``rho_multidet`` of two events (paper Eq. 18), with every term.

    Parameters
    ----------
    event_a, event_b : Event
    pairs : "all", "same" or list of "IFO_A:IFO_B"
        Detector pairs to use (see ``detector_pairs``).
    o_sky : float, optional
        Sky-map overlap; ``OccamResult.rho_multidet_sky`` is then ``rho_multidet * o_sky``.
    f_lower, f_upper, chop
        Passed to ``occam.core.occam_term`` for every term.

    Returns
    -------
    OccamResult
    """
    if chop:
        for label, ev in (("event_a", event_a), ("event_b", event_b)):
            if ev.tau is None:
                raise ValueError(f"{label} has no tau_minus / tau_plus; they are needed with chop=True")

    strains_fd: dict[tuple[str, str], FDStrain] = {}

    def strain_fd(label: str, event: Event, ifo: str) -> FDStrain:
        """The strain of ``event`` in ``ifo``, chopped and transformed on first use and kept for its other terms."""
        if (label, ifo) not in strains_fd:
            ds = event.strains[ifo]
            names = (f"{label} in {ifo}", f"t_coa of {label} in {ifo}", f"tau of {label}")
            strains_fd[label, ifo] = _chop_strain_fd(ds.strain, ds.t_coa, event.tau, chop, names)
        return strains_fd[label, ifo]

    terms: list[DetectorTerm] = []
    for ifo_a, ifo_b in detector_pairs(event_a.strains, event_b.strains, pairs):
        side_a = (event_a, event_a.strains[ifo_a], strain_fd("event_a", event_a, ifo_a))
        side_b = (event_b, event_b.strains[ifo_b], strain_fd("event_b", event_b, ifo_b))
        (ev1, ds1, sfd1), (ev2, ds2, sfd2), swapped = order_by_snr(side_a, side_b, side_a[1].snr, side_b[1].snr)
        result = _occam_term(sfd1, sfd2, ev1.h_power, ds1.psd, ds2.psd, ds1.snr, ds2.snr, f_lower=f_lower,
                             f_upper=f_upper)
        terms.append(DetectorTerm(ifo_a=ifo_a, ifo_b=ifo_b, swapped=swapped, result=result))
    return OccamResult(terms=terms, o_sky=o_sky)
