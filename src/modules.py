import bisect
import os
import re
from collections import defaultdict
from io import TextIOBase

import numpy as np

# everything 0-based


####################################################################################
##############             IO                              #########################
####################################################################################


class PositionMask:
    """Set of 0-based positions kept as sorted [start, end) intervals, so a BED mask over
    millions of bases costs a few numbers, not one dict entry per base."""

    def __init__(self, intervals=()):
        merged = []
        for st, en in sorted(intervals):
            if en <= st:
                continue
            if merged and st <= merged[-1][1]:
                merged[-1][1] = max(merged[-1][1], en)
            else:
                merged.append([st, en])
        self._starts = [m[0] for m in merged]
        self._ends = [m[1] for m in merged]

    def __contains__(self, pos) -> bool:
        k = bisect.bisect_right(self._starts, pos) - 1
        return k >= 0 and pos < self._ends[k]

    def intervals(self):
        return list(zip(self._starts, self._ends))

    def with_positions(self, positions):
        return PositionMask(self.intervals() + [(p, p + 1) for p in positions])

    def array(self, n: int):
        """Boolean list of length n: is each position masked."""
        out = [False] * n
        for st, en in zip(self._starts, self._ends):
            if st >= n:
                break
            out[st : min(en, n)] = [True] * (min(en, n) - st)
        return out


def load_bed(bed_path: str):
    """
    Reads a BED file and returns {chrom: PositionMask} of the positions it covers
    (unknown chromosomes give an empty mask). BED is 0-based, half-open.
    """
    intervals = defaultdict(list)
    if bed_path is not None:
        with open(bed_path, "rt") as f:
            for line in f:
                line = line.rstrip("\n")
                if (
                    not line
                    or line.startswith("#")
                    or line.startswith("track ")
                    or line.startswith("browser ")
                ):
                    continue
                fields = line.split("\t")
                if len(fields) < 3:
                    raise ValueError(
                        f"{bed_path}: BED line needs 3 tab-separated fields: {line!r}"
                    )
                intervals[fields[0]].append((int(fields[1]), int(fields[2])))
    result = defaultdict(PositionMask)
    for chrom, ivs in intervals.items():
        result[chrom] = PositionMask(ivs)
    return result


def load_fasta(fafile):
    entries = {}
    current_header = None
    current_sequence = []
    fh = None
    if isinstance(fafile, TextIOBase):
        fh = fafile
    else:
        fh = open(fafile, "r")

    for line in fh:
        line = line.rstrip()  # remove trailing \n

        if line.startswith(">"):
            # Save previous entry if exists
            if current_header is not None:
                seq = "".join(current_sequence)
                entries[current_header] = seq

            # Start new entry; get rid of >
            current_header = line[1:]
            # split and get rid of anything after whitespace
            if re.search(r"\s", current_header):
                current_header = re.split(r"\s+", current_header)[0]
            current_sequence = []
        elif line and current_header is not None:
            # Add sequence line (skip empty lines)
            current_sequence.append(line)

    # Don't forget the last entry!
    if current_header is not None:
        seq = "".join(current_sequence)
        entries[current_header] = seq
    fh.close()

    return entries


class Writer:
    def __init__(self, outfile):
        # output goes to <outfile>.tmp and is renamed on a clean exit, so a crash never leaves a
        # half-written file that looks valid (use as a context manager)
        self.outfile = outfile
        self.file_handle = None
        self.should_close = False
        if outfile is not None:
            self.file_handle = open(f"{outfile}.tmp", "w")
            self.should_close = True

    def write(self, towrite: str):
        if self.file_handle is not None:
            self.file_handle.write(towrite + "\n")
        else:
            print(towrite)

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_val, exc_tb):
        if self.should_close and self.file_handle is not None:
            self.file_handle.close()
            self.file_handle = None
            if exc_type is None:
                os.replace(f"{self.outfile}.tmp", self.outfile)
            else:
                os.unlink(f"{self.outfile}.tmp")


class SeqEntryReader:
    """
    Simple iterator over SeqEntry file that yields one record at a time.


    Usage:
        for se in SeqEntry("seqentryfile.se"):
            ...
    """

    def __init__(self, file, need_ambcov=True, only=None):
        # only: optional name predicate; other records are skipped without being parsed
        self.file = file
        self._only = only
        self._file = None
        self._should_close = False
        self._need_ambcov = need_ambcov

    def __iter__(self):
        self._open_file()
        self._activeSeq = None
        self._activeLines = []
        return self

    def __next__(self):
        while True:
            line = self._file.readline()
            if not line:
                # End of file — yield last record if any
                if self._activeSeq:
                    lines, self._activeSeq, self._activeLines = (
                        self._activeLines,
                        None,
                        [],
                    )
                    if self._wanted(lines[0]):
                        return SeqEntry.parse(lines, need_ambcov=self._need_ambcov)
                self.close()
                raise StopIteration

            line = line.rstrip("\n\r")
            line = line.strip()
            if not line:  # skip empty lines
                continue
            seqName = line.split("\t")[0]

            # first record; initialize
            if self._activeSeq is None:
                self._activeSeq = seqName
                self._activeLines = [line]
            # new record; safe and start new one
            elif seqName != self._activeSeq:
                # New record starts; hand back the previous one
                lines = self._activeLines
                self._activeSeq = seqName
                self._activeLines = [line]
                if self._wanted(lines[0]):
                    return SeqEntry.parse(lines, need_ambcov=self._need_ambcov)
            else:
                self._activeLines.append(line)

    def _wanted(self, first_line: str) -> bool:
        return self._only is None or self._only(first_line.split("\t")[0])

    def _open_file(self):
        if self._file is not None:
            return
        if hasattr(self.file, "readline"):
            # already a file object
            self._file = self.file
            self._should_close = False
        else:
            # assume it's a path
            path = self.file
            if path.endswith((".gz", ".gzip")):
                import gzip

                self._file = gzip.open(path, "rt")
            else:
                self._file = open(path, "r")
            self._should_close = True

    def close(self):
        if self._should_close and self._file is not None:
            self._file.close()
            self._file = None

    def __enter__(self):
        self._open_file()
        return self

    def __exit__(self, exc_type, exc_val, exc_tb):
        self.close()


def isssnp(refc, hash, cov, minc, minfreq):
    # refc = A
    # hash =
    if cov == 0:
        return False
    if "A" != refc:
        ac = hash["A"]
        af = float(ac) / float(cov)
        if ac >= minc and af >= minfreq:
            return True
    if "T" != refc:
        tc = hash["T"]
        tf = float(tc) / float(cov)
        if tc >= minc and tf >= minfreq:
            return True
    if "C" != refc:
        cc = hash["C"]
        cf = float(cc) / float(cov)
        if cc >= minc and cf >= minfreq:
            return True
    if "G" != refc:
        gc = hash["G"]
        gf = float(gc) / float(cov)
        if gc >= minc and gf >= minfreq:
            return True
    return False


####################################################################################
##############             Normalization.                  #########################
####################################################################################


def window_median(cov, window: int) -> float:
    """
    Median over consecutive windows of `window` positions of the mean depth per window.
    At low depth per-position depths are small integers, so a plain median sticks to
    an integer; window means are not, and their median still ignores repeats and
    spikes that cover less than half of the windows.
    window=0 gives the plain per-position median (old behaviour).
    A last window shorter than window/2 is dropped; a sequence of at most one window
    returns its plain mean.
    """
    if window <= 0:
        return float(np.median(np.asarray(cov, dtype=float)))
    return float(np.median(window_means(cov, window)))


class NormFactor:
    def _getCovTriplet(cov: list, qlen: int):
        if qlen == 0:
            mcov = float(sum(cov)) / float(len(cov))
            return [mcov, None, None]

        cov = sorted(
            cov
        )  # copy — cov may be a view into se.cov; must not sort in place
        first = cov[:qlen]
        middle = cov[qlen:-qlen]
        last = cov[-qlen:]
        mfirst = float(sum(first)) / float(len(first))
        mmiddle = float(sum(middle)) / float(len(middle))
        mlast = float(sum(last)) / float(len(last))
        return [mmiddle, mfirst, mlast]

    @classmethod
    def getCovStat(cls, se, minDistance: int, quantile: int):
        if not 0 <= quantile < 50:
            raise ValueError(f"quantile must be 0-49, got {quantile}")
        if minDistance < 0:
            raise ValueError(f"end distance must be >= 0, got {minDistance}")
        cov = se.cov
        ambcov = se.ambcov
        if minDistance > 0:
            cov = cov[minDistance:-minDistance]
            ambcov = ambcov[minDistance:-minDistance]
        assert len(cov) == len(ambcov)
        if len(cov) == 0:
            return [
                None,
            ] * 6
        qfrac = float(quantile) / 100.0
        qlen = int(len(cov) * qfrac)
        covtrip = NormFactor._getCovTriplet(cov, qlen)
        ambcovtrip = NormFactor._getCovTriplet(ambcov, qlen)
        toret = []
        toret.extend(covtrip)
        toret.extend(ambcovtrip)
        return toret

    @classmethod
    def perScgDepths(cls, seqEntries: list, minDistance: int, window: int = 0):
        # ([(scg name, window median depth)], positions, zero positions) over the usable SCGs
        assert minDistance >= 0
        depths = []
        total_positions = 0
        zero_positions = 0
        for se in seqEntries:
            if se.cov is None or len(se.cov) == 0:
                continue
            cov = se.cov
            if minDistance > 0:
                cov = cov[minDistance:-minDistance]
            if len(cov) == 0:
                continue
            total_positions += len(cov)
            zero_positions += int(np.count_nonzero(np.asarray(cov) == 0))
            depths.append((se.seqname, window_median(cov, window)))
        return depths, total_positions, zero_positions

    @classmethod
    def computeNormStats(cls, seqEntries: list, minDistance: int, window: int = 0):
        return cls.normStatsFromDepths(
            *NormFactor.perScgDepths(seqEntries, minDistance, window)
        )

    @classmethod
    def normStatsFromDepths(
        cls, depths: list, total_positions: int, zero_positions: int
    ):
        per_scg_medians = [d for _, d in depths]

        if len(per_scg_medians) == 0:
            raise Exception(
                "Unable to normalize; no valid coverage for a single copy gene"
            )

        # median of per-SCG medians: a few spiked genes cannot move the factor
        normfactor = float(np.median(per_scg_medians))

        if normfactor == 0:
            zero_pct = 100.0 * zero_positions / total_positions
            raise Exception(
                f"Insufficient coverage to normalize: {zero_pct:.1f}% of single-copy-gene "
                "positions have zero read depth, so no reliable normalization factor could "
                "be computed. Please check your sequencing depth or input data."
            )

        return normfactor, len(per_scg_medians), zero_positions / total_positions

    @classmethod
    def scgSpread(cls, depths: dict, normfactor: float):
        # per-SCG depth relative to the factor, and the CV (SD/mean, n-1) of the per-SCG depths
        vals = np.asarray([d for _, d in depths], dtype=float)
        cv = (
            float(np.std(vals, ddof=1) / np.mean(vals))
            if len(vals) > 1 and np.mean(vals) > 0
            else float("nan")
        )
        rows = [(n, d, d / normfactor) for n, d in depths]
        return rows, cv


def depth_class(scg_depth: float) -> str:
    # bands from docs/validation.md: shift vs full data grows below 3x and per-feature noise below 1x
    if scg_depth >= 3:
        return ">=3x"
    if scg_depth >= 1:
        return "1-3x"
    return "<1x"


class GCModel:
    """
    GC bias of fragment coverage in one sample, learnt from the reads on the single-copy
    genes (Benjamini & Speed 2012, Nucleic Acids Res 40:e72).

    observed[b]: SCG fragments whose reference GC falls in bin b.
    expected[b]: for the same fragment lengths, the share of SCG start positions whose
                 fragment falls in bin b, scaled to the observed fragment count.
    Both are smoothed over GC with the same Gaussian kernel (SD `bandwidth`) and
    factor = smoothed observed / smoothed expected, so neighbouring bins share data and
    sparse bins cannot swing the curve. A read weighs 1/factor of its fragment's GC, so
    the SCG reads keep their total. A bin is supported when its smoothed expected count
    is >= min_expected. Outside that range the SCGs say nothing about the bias, so reads
    there are not corrected (weight 1) and are counted as outside support (bam2so's
    .gcreads.tsv); extrapolating the edge of the curve was wrong on unbiased human reads,
    whose AT-rich AMY genes lie below the GC range of the GC-rich BUSCO SCGs. With fewer than
    min_fragments usable SCG fragments the model is skipped (every weight 1), because a
    curve from so few reads adds more noise than it removes. Weights are capped at max_weight so a few rare reads
    cannot carry a feature. GC is counted over A/C/G/T only; fragments with more than
    10 % other bases (masked N) are left out of the model and get weight 1.
    Multi-copy stretches inside SCGs would swamp the counts (in dog, two SCGs carry 90 %
    of the SCG reads in a few kb), so positions deeper than spike * median SCG depth + 5
    are masked: fragments touching them are not observed and their starts not expected.
    """

    def __init__(
        self,
        bin_width: float = 0.02,
        min_expected: float = 100.0,
        max_weight: float = 5.0,
        spike: float = 3.0,
        bandwidth: float = 0.03,
        min_fragments: int = 5000,
    ):
        self.bw = bin_width
        self.bandwidth = bandwidth
        self.min_fragments = min_fragments
        self.skipped = False
        self.nbins = int(round(1.0 / bin_width))
        self.min_expected = min_expected
        self.max_weight = max_weight
        self.spike = spike
        self.observed = self.expected = self.factor = self.supported = None
        self.n_masked_fragments = 0

    @staticmethod
    def prefix(seq: str):
        """Cumulative G+C and A+C+G+T counts, so the GC of any span is two lookups."""
        s = np.frombuffer(seq.upper().encode(), dtype=np.uint8)
        gc = np.isin(s, (71, 67))
        acgt = gc | np.isin(s, (65, 84))
        return (
            np.concatenate(([0], np.cumsum(gc))),
            np.concatenate(([0], np.cumsum(acgt))),
        )

    @staticmethod
    def span_gc(pre, start: int, end: int):
        g, a = pre
        end = min(end, len(a) - 1)
        if end <= start:
            return None
        n = a[end] - a[start]
        if n < 0.9 * (end - start):
            return None
        return float(g[end] - g[start]) / float(n)

    def _bin(self, gc):
        return np.minimum((np.asarray(gc) / self.bw).astype(int), self.nbins - 1)

    def fit(self, prefixes: dict, fragments):
        """prefixes: seqname -> prefix(); fragments: iterable of (seqname, start, end) on the SCGs."""
        fragments = [f for f in fragments if f[0] in prefixes]
        # depth per SCG from the fragments, then mask spikes (multi-copy stretches)
        depth = {
            k: np.zeros(len(a)) for k, (g, a) in prefixes.items()
        }  # len(seq)+1, last slot spare
        for name, st, en in fragments:
            n = len(depth[name]) - 1
            depth[name][max(st, 0)] += 1
            depth[name][min(en, n)] -= 1
        meds = [np.median(np.cumsum(d)[:-1]) for d in depth.values() if len(d) > 1]
        thr = self.spike * float(np.median(meds)) + 5.0
        maskpre = {
            k: np.concatenate(([0], np.cumsum(np.cumsum(d)[:-1] > thr)))
            for k, d in depth.items()
        }

        obs = np.zeros(self.nbins)
        lengths = defaultdict(int)
        self.n_masked_fragments = 0
        for name, st, en in fragments:
            mp = maskpre[name]
            if mp[min(en, len(mp) - 1)] - mp[max(st, 0)] > 0:
                self.n_masked_fragments += 1
                continue
            gc = self.span_gc(prefixes[name], st, en)
            if gc is None:
                continue
            obs[self._bin(gc)] += 1
            lengths[en - st] += 1
        if obs.sum() == 0:
            raise Exception("GC model: no usable reads on the single-copy genes")
        if obs.sum() < self.min_fragments:
            self.skipped = True
        exp = np.zeros(self.nbins)
        for L, n in lengths.items():
            hist = np.zeros(self.nbins)
            for k, (g, a) in prefixes.items():
                if len(a) - 1 < L:
                    continue
                gc_n = g[L:] - g[:-L]
                ac_n = a[L:] - a[:-L]
                mp = maskpre[k]
                ok = (ac_n >= 0.9 * L) & ((mp[L:] - mp[:-L]) == 0)
                if ok.any():
                    hist += np.bincount(
                        self._bin(gc_n[ok] / ac_n[ok]), minlength=self.nbins
                    )
            if hist.sum() > 0:
                exp += n * hist / hist.sum()
        self.observed, self.expected = obs, exp
        c = (np.arange(self.nbins) + 0.5) * self.bw
        K = np.exp(-0.5 * ((c[:, None] - c[None, :]) / self.bandwidth) ** 2)
        so, se = K @ obs, K @ exp
        sup = se >= self.min_expected
        if not sup.any() or self.skipped:
            self.skipped = True
            self.factor, self.supported = (
                np.ones(self.nbins),
                np.zeros(self.nbins, dtype=bool),
            )
            return self
        idx = np.flatnonzero(sup)
        near = idx[np.abs(np.arange(self.nbins)[:, None] - idx[None, :]).argmin(axis=1)]
        f = np.where(se > 0, so / np.where(se > 0, se, 1), 0.0)
        self.factor = f[near]
        self.supported = sup
        return self

    def in_support(self, gc) -> bool:
        return gc is not None and bool(self.supported[self._bin(gc)])

    def _bin_weight(self, b: int) -> float:
        if not self.supported[b]:
            return 1.0
        f = self.factor[b]
        return self.max_weight if f <= 1.0 / self.max_weight else 1.0 / f

    def weight(self, gc) -> float:
        return 1.0 if gc is None else self._bin_weight(self._bin(gc))

    def summary(self) -> str:
        n = int(self.observed.sum())
        if self.skipped:
            return (
                f"GC model skipped: {n} usable SCG fragments, fewer than {self.min_fragments}; "
                "reads are not GC-corrected"
            )
        idx = np.flatnonzero(self.supported)
        lo, hi = idx[0] * self.bw, (idx[-1] + 1) * self.bw
        fs = self.factor[self.supported]
        return (
            f"GC model from {n} SCG fragments ({self.n_masked_fragments} in "
            f"multi-copy stretches left out): supported GC {lo:.2f}-{hi:.2f}, "
            f"factor {fs.min():.2f}-{fs.max():.2f}"
        )

    def to_tsv(self) -> str:
        rows = ["gc_bin_start\tobserved\texpected\tfactor\tweight\tsupported"]
        for b in range(self.nbins):
            f, w = self.factor[b], self._bin_weight(b)
            rows.append(
                f"{b * self.bw:.2f}\t{int(self.observed[b])}\t{self.expected[b]:.2f}\t{f:.4f}\t{w:.4f}\t{int(self.supported[b])}"
            )
        return "\n".join(rows) + "\n"

    @classmethod
    def from_tsv(cls, text: str, max_weight: float = 5.0):
        """Model back from to_tsv output (REVEAL gcmodel, or an earlier bam2so run)."""
        rows = [r.split("\t") for r in text.strip().splitlines()[1:]]
        if len(rows) < 2 or any(len(r) < 6 for r in rows):
            raise ValueError(
                "not a GC model TSV (expected the 6-column table from REVEAL gcmodel or bam2so)"
            )
        m = cls(
            bin_width=round(float(rows[1][0]) - float(rows[0][0]), 6),
            max_weight=max_weight,
        )
        if len(rows) != m.nbins:
            raise ValueError(f"GC model: {len(rows)} bins, expected {m.nbins}")
        m.observed = np.array([float(r[1]) for r in rows])
        m.expected = np.array([float(r[2]) for r in rows])
        m.factor = np.array([float(r[3]) for r in rows])
        m.supported = np.array([r[5] == "1" for r in rows])
        m.skipped = not m.supported.any()
        return m


def usable_read(read) -> bool:
    """Mapped, primary alignment with a CIGAR: the reads bam2so and gcmodel both count."""
    return not (
        read.is_unmapped
        or read.is_secondary
        or read.is_supplementary
        or read.cigarstring is None
        or read.cigarstring == "*"
    )


def fragment_span(read):
    """(start, end, counts_for_model) of the DNA fragment a read comes from, 0-based half-open.
    Merged or single reads: the aligned span. Proper pairs: the template span, counted once (by the
    leftmost mate) so a fragment is not counted twice in the GC model."""
    if read.is_paired and read.is_proper_pair and read.template_length != 0:
        tl = read.template_length
        if tl > 0:
            return read.reference_start, read.reference_start + tl, True
        return read.next_reference_start, read.next_reference_start - tl, False
    return read.reference_start, read.reference_end, True


def window_means(cov, window: int):
    # the window means behind window_median (same edge rules); None if window <= 0
    cov = np.asarray(cov, dtype=float)
    if window <= 0:
        return None
    if len(cov) <= window:
        return np.array([cov.mean()])
    nfull = len(cov) // window
    means = list(cov[: nfull * window].reshape(nfull, window).mean(axis=1))
    if len(cov) - nfull * window >= window / 2:
        means.append(cov[nfull * window :].mean())
    return np.asarray(means)


####################################################################################
##############             SeqEntry + Indel SNP            #########################
####################################################################################


class Indel:
    @classmethod
    def parse(cls, e):
        if len(e) != 5:
            raise Exception(f"Cannot parse Indel {e}")
        ref, type, pos, length, count = e[0], e[1], int(e[2]), int(e[3]), float(e[4])
        return Indel(ref, type, pos, length, count)

    def __init__(self, ref: str, type: str, pos: int, length: int, count):
        self.ref = ref
        self.type = type  # ins or del
        self.pos = pos
        self.length = length
        self.count = count

    def __str__(self):
        # ref, type, pos, length, count
        tp = [self.ref, self.type, f"{self.pos}", f"{self.length}", f"{self.count:.2f}"]
        tp = "\t".join(tp)
        return tp

    def normalize(self, normfactor: float):
        ni = Indel(
            self.ref, self.type, self.pos, self.length, float(self.count) / normfactor
        )
        return ni


class SNP:
    @classmethod
    def parse(cls, e):
        if len(e) != 8:
            raise Exception(f"Cannot parse SNP {e}")
        ref, _type, pos, refc, ac, tc, cc, gc = (
            e[0],
            e[1],
            int(e[2]),
            e[3],
            float(e[4]),
            float(e[5]),
            float(e[6]),
            float(e[7]),
        )
        return SNP(ref, pos, refc, ac, tc, cc, gc)

    def __init__(self, ref: str, pos: int, refc: str, ac, tc, cc, gc):
        self.ref = ref
        self.pos = pos
        self.refc = refc
        self.ac = ac
        self.tc = tc
        self.gc = gc
        self.cc = cc

    def __str__(self):
        # ref, 'snp', pos, refc, ac tc cc gc
        tp = [
            self.ref,
            "snp",
            f"{self.pos}",
            self.refc,
            f"{self.ac:.2f}",
            f"{self.tc:.2f}",
            f"{self.cc:.2f}",
            f"{self.gc:.2f}",
        ]
        tp = "\t".join(tp)
        return tp

    def normalize(self, normFactor: float):
        acn = float(self.ac) / normFactor
        tcn = float(self.tc) / normFactor
        ccn = float(self.cc) / normFactor
        gcn = float(self.gc) / normFactor
        ns = SNP(self.ref, self.pos, self.refc, acn, tcn, ccn, gcn)
        return ns


class SeqEntry:
    @classmethod
    def parse(cls, lines, need_ambcov=True):
        activeName = None
        covar = None
        ambcovar = None
        ambcov_seen = False
        snplist = []
        indellist = []

        for line in lines:
            tmp = line.split("\t")
            sn = tmp[0]
            if activeName is None:
                activeName = sn
            assert sn == activeName
            feature = tmp[1]
            if feature == "ins" or feature == "del":
                indel = Indel.parse(tmp)
                indellist.append(indel)
            elif feature == "snp":
                snp = SNP.parse(tmp)
                snplist.append(snp)
            elif feature == "cov":
                if covar is not None:
                    raise Exception(f"two coverage arrays for sequence {sn}")
                covar = np.fromstring(tmp[2], dtype=np.float64, sep=" ")
            elif feature == "ambcov":
                if ambcov_seen:
                    raise Exception(f"two amb coverage arrays for sequence {sn}")
                ambcov_seen = True
                # skip the float conversion entirely when the caller doesn't need it —
                # this array is as large as cov and often unused (e.g. SNP-only stats)
                if need_ambcov:
                    ambcovar = np.fromstring(tmp[2], dtype=np.float64, sep=" ")
            else:
                raise Exception(f"Unknown feature {feature}")
        if covar is None:
            raise Exception(f"No coverage for {activeName}")
        if not ambcov_seen:
            raise Exception(f"No ambiguous coverage for {activeName}")
        return SeqEntry(activeName, covar, ambcovar, snplist, indellist)

    def __init__(self, seqname: str, cov, ambcov, snplist, indellist):
        self.seqname = seqname
        self.cov = cov
        self.ambcov = ambcov
        self.snplist = snplist
        self.indellist = indellist

    def __str__(self):
        # cov
        tmp = " ".join(map("{:.2f}".format, self.cov))
        tpcov = "\t".join([self.seqname, "cov", tmp])
        # ambcov
        tmp = " ".join(map("{:.2f}".format, self.ambcov))
        tpambcov = "\t".join([self.seqname, "ambcov", tmp])
        tp = [tpcov, tpambcov]
        for s in self.snplist:
            tp.append(str(s))
        for id in self.indellist:
            tp.append(str(id))
        topr = "\n".join(tp)
        return topr

    def normalize(self, normfactor: float):
        cov = np.asarray(self.cov, dtype=float) / normfactor
        ambcov = np.asarray(self.ambcov, dtype=float) / normfactor
        snplist = []
        for s in self.snplist:
            snplist.append(s.normalize(normfactor))
        indellist = []
        for i in self.indellist:
            indellist.append(i.normalize(normfactor))
        return SeqEntry(self.seqname, cov, ambcov, snplist, indellist)


####################################################################################
##############             Seqbuilder.                     #########################
####################################################################################


_BASE_CODE = np.full(
    256, -1, dtype=np.int8
)  # A,T,C,G -> 0..3, everything else -1 (column order of SNP)
for _i, _b in enumerate(b"ATCG"):
    _BASE_CODE[_b] = _i


class SeqBuilder:
    def __init__(self, seq: str, seqname: str, minmapq: int):
        self.seq = seq
        self.seqlen = len(seq)
        self.seqname = seqname
        self.snpar = np.zeros((self.seqlen, 4), dtype=np.int32)  # columns A,T,C,G
        self.covar = np.zeros(self.seqlen)
        self.ambcovar = np.zeros(self.seqlen)
        self.rawcovar = np.zeros(
            self.seqlen, dtype=np.int32
        )  # unweighted; SNP/indel frequencies use it, they are allele counts
        self.inscol = []
        self.delcol = []
        self.minmapq = minmapq

    def __parse_cigar(self, cigar: str):
        """Parse CIGAR string into list of (op, length) tuples."""
        return [(op, int(n)) for n, op in re.findall(r"(\d+)(\D)", cigar)]

    def __add_coverage(self, refpos: int, ops, mapq: int, weight: float = 1.0):
        # only M/=/X add coverage; deletions and N add none (at the moment)
        rpos = refpos  # 0-based everything
        for op, length in ops:
            if op in ("D", "N"):
                rpos += length
            elif op in ("M", "=", "X"):
                end = min(rpos + length, self.seqlen)
                if rpos < end:
                    self.covar[rpos:end] += weight
                    self.rawcovar[rpos:end] += 1
                    if mapq < self.minmapq:
                        self.ambcovar[rpos:end] += weight
                rpos += length

    def __add_indels(self, refpos: int, ops):
        rpos = refpos  # 0-based everything
        ### ref     ATTTAAACCCC---AAAA
        ### que.    ATTT---CCCCTTTAAAA
        ###             D      I
        for op, length in ops:
            if op == "I":
                self.inscol.append((rpos, length))
            elif op in ("D", "N"):
                self.delcol.append((rpos, length))
                rpos += length
            elif op in ("M", "=", "X"):
                rpos += length

    def __add_snps(self, refpos: int, ops, seq: str):
        rpos = refpos  # 0-based everything
        qpos = 0
        for op, length in ops:
            if op in ("S", "I"):  # in the read sequence, not on the reference
                qpos += length  # hard clip (H) is not in the read sequence
            elif op in ("D", "N"):
                rpos += length
            elif op in ("M", "=", "X"):
                if len(seq) < qpos + length:
                    raise ValueError(
                        f"read sequence shorter than its CIGAR in {self.seqname}"
                    )
                n = min(length, self.seqlen - rpos)
                if n > 0:
                    codes = _BASE_CODE[
                        np.frombuffer(seq[qpos : qpos + n].encode(), dtype=np.uint8)
                    ]
                    ok = codes >= 0
                    self.snpar[np.arange(rpos, rpos + n)[ok], codes[ok]] += 1
                rpos += length
                qpos += length

    def add_read(
        self, refpos: int, cigar: str, mapq: int, seq: str, weight: float = 1.0
    ):
        # weight: GC-correction weight of the read (GCModel.weight); 1.0 means uncorrected

        ops = self.__parse_cigar(cigar)
        self.__add_coverage(
            refpos, ops, mapq, weight
        )  # increase coverage; only cigar and mapquality considered
        self.__add_indels(
            refpos, ops
        )  # add indels; only cigar considered; mapq ignored
        self.__add_snps(
            refpos, ops, seq
        )  # add snps; only cigar considered; mapq ignored

    def toSeqEntry(self, mcsnp, mfsnp, mcindel, mfindel):
        snplist = []
        for i in np.flatnonzero(self.rawcovar):
            refc = self.seq[i]
            cov = int(self.rawcovar[i])
            a, t, c, g = (int(x) for x in self.snpar[i])
            if isssnp(refc, {"A": a, "T": t, "C": c, "G": g}, cov, mcsnp, mfsnp):
                snpentry = SNP(
                    self.seqname, int(i), refc, a, t, c, g
                )  # 0-based snp position
                snplist.append(snpentry)

        indellist = []
        # INSERTIONS
        tmp = defaultdict(int)
        for ins in self.inscol:
            tmp[ins] += 1
        for ins, count in tmp.items():
            pos = ins[0]  # -1 # position in ins is 0-based everything
            cov = self.rawcovar[
                max(pos - 1, 0)
            ]  # pos==0: no base before insertion, use covar[0]
            if cov == 0:
                continue
            insfreq = float(count) / float(cov)
            if count >= mcindel and insfreq >= mfindel:
                id = Indel(self.seqname, "ins", ins[0], ins[1], count)
                indellist.append(id)

        # DELETIONS; kept separate on purpose; in case I want to treat them differentially later
        tmp = defaultdict(int)
        for de in self.delcol:
            tmp[de] += 1
        for de, count in tmp.items():
            pos = de[0]  # -1 # 0-based everything
            cov = self.rawcovar[
                max(pos - 1, 0)
            ]  # pos==0: no base before deletion, use covar[0]
            if cov == 0:
                continue
            defreq = float(count) / float(cov)
            if count >= mcindel and defreq >= mfindel:
                id = Indel(self.seqname, "del", de[0], de[1], count)
                indellist.append(id)

        se = SeqEntry(self.seqname, self.covar, self.ambcovar, snplist, indellist)
        return se


####################################################################################
##############             Plotable formater               #########################
####################################################################################
####  ATTENTION ATTENTION ATTENTION ATTENTION ATTENTION ATTENTION ATTENTION ########
####  ATTENTION ATTENTION ATTENTION ATTENTION ATTENTION ATTENTION ATTENTION ########
###### 1-based output for R.    1-based output for R.    1-based output for R ######
####  ATTENTION ATTENTION ATTENTION ATTENTION ATTENTION ATTENTION ATTENTION ########
###### 1-based output for R.    1-based output for R.    1-based output for R ######


class PlotableFormater:
    ####################################################################################
    #### offset switching from 0-based to 1-based
    offset = 1

    @classmethod
    def prepareCoveragForPrint(
        cls, seqname: str, cov: list, sampleid: str, covtype: str, bin_size: int = 1
    ):
        tmp = []
        n = len(cov)
        if bin_size <= 1:
            for i, c in enumerate(cov):
                tmp.append([seqname, sampleid, covtype, str(i + cls.offset), str(c)])
        else:
            for start in range(0, n, bin_size):
                end = min(start + bin_size, n)
                chunk = cov[start:end]
                avg = sum(chunk) / len(chunk)
                mid_pos = start + (end - start) // 2 + cls.offset
                tmp.append([seqname, sampleid, covtype, str(mid_pos), str(avg)])

        if not tmp:
            return tmp

        # R-polygon necessity
        first, last = tmp[0], tmp[-1]
        tmp.insert(0, [first[0], first[1], first[2], first[3], "0.0"])
        tmp.append([last[0], last[1], last[2], last[3], "0.0"])
        return tmp

    @classmethod
    def prepareSNPForPrint(cls, se: SeqEntry, sampleid: str, tomask):
        toret = []
        for s in se.snplist:
            if s.pos in tomask:
                continue
            # seqname, sampleid, snp, pos, refc, ac, tc, cc, gc
            # SNP(ref,pos,refc,ac,tc,cc,gc)
            a = {"A": s.ac, "T": s.tc, "C": s.cc, "G": s.gc}
            for base, count in a.items():
                if count == 0 or base == s.refc:
                    continue
                tmp = [
                    se.seqname,
                    sampleid,
                    "snp",
                    str(s.pos + PlotableFormater.offset),
                    s.refc,
                    base,
                    str(count),
                ]
                toret.append(tmp)
        return toret

    @classmethod
    def prepareIndelForPrint(cls, se: SeqEntry, sampleid: str, tomask):
        toret = []
        for i in se.indellist:
            if i.type == "ins":
                # 123456---789012
                # 012345---678901 0-based = (6,3) insertions
                # AAATTT---CCCGGG
                #    TTTAAACCC
                if i.pos in tomask:
                    continue
                # seqname, sampleid, del, pos, length, count
                # intentionally not using PlotableFormater.offset since I think first coordindate of insertion is better
                tmp = [
                    se.seqname,
                    sampleid,
                    "ins",
                    str(i.pos),
                    str(i.length),
                    str(i.count),
                ]
                toret.append(tmp)
                # ref:str,type:str,pos:int,length:int,count

            elif i.type == "del":
                # 123456890123
                # 012345678901.  0-based = (6,3) deletion
                # AAATTTCCCGGG
                #    TTT---AAA
                # seqname, sampleid, ins, startpos, endpos, startcov,endcov, count

                startpos = i.pos  # eg 6
                endpos = startpos + i.length  # eg 9 = 6+3
                if startpos in tomask or endpos in tomask:
                    continue
                startcov = float(
                    se.cov[max(startpos - 1, 0)]
                )  # startcov at 5 = 6-1; startpos==0: no base before deletion, use cov[0]
                endcov = float(se.cov[endpos])  # endcov at 9

                # note startpos does not get PlottableFormat.offset on purpose! endpos needs offset
                # desired startpos in 1-based = 6; endpos = 10
                tmp = [
                    se.seqname,
                    sampleid,
                    "del",
                    str(startpos),
                    str(endpos + PlotableFormater.offset),
                    str(startcov),
                    str(endcov),
                    str(i.count),
                ]
                toret.append(tmp)

            else:
                raise Exception(f"invalid type{i.type}")
        return toret

    @classmethod
    def applyMask(cls, cov, ambcov, localmask, ymax):
        """
        Zero out cov/ambcov at masked or ymax-exceeding positions; mcov holds what was removed.
        Pure: returns new cov, ambcov, mcov, mask (a PositionMask) and never mutates its inputs.
        """
        n = len(cov)
        cov = list(cov)
        ambcov = list(ambcov)
        mcov = [0] * n
        masked = localmask.array(n)
        newly = []

        for i in range(n):
            c = cov[i]
            # mask coverage if either in localmask or coverage exceeds ymax
            if masked[i]:
                ambcov[i] = 0
                mcov[i] = cov[i]
                cov[i] = 0
            elif ymax is not None and c > ymax:
                ambcov[i] = 0
                mcov[i] = ymax
                cov[i] = 0
                newly.append(i)

        return cov, ambcov, mcov, localmask.with_positions(newly)

    @classmethod
    def prepareForPrint(
        cls, se: SeqEntry, sampleid: str, tomask, ymax, bin_size: int = 1
    ):
        # get local masking
        localmask = tomask[se.seqname]  # bed is 0-based
        cov, ambcov, mcov, mask = cls.applyMask(se.cov, se.ambcov, localmask, ymax)

        lines = []
        covt = PlotableFormater.prepareCoveragForPrint(
            se.seqname, cov, sampleid, "cov", bin_size
        )
        ambcovt = PlotableFormater.prepareCoveragForPrint(
            se.seqname, ambcov, sampleid, "ambcov", bin_size
        )
        mcovt = PlotableFormater.prepareCoveragForPrint(
            se.seqname, mcov, sampleid, "mcov", bin_size
        )
        lines.extend(covt)
        lines.extend(ambcovt)
        lines.extend(mcovt)

        snps = PlotableFormater.prepareSNPForPrint(se, sampleid, mask)
        lines.extend(snps)
        indels = PlotableFormater.prepareIndelForPrint(se, sampleid, mask)
        lines.extend(indels)

        return lines
