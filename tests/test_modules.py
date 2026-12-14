import gzip
from io import StringIO
from pathlib import Path

import numpy as np
import pytest

from modules import (
    SNP,
    GCModel,
    Indel,
    NormFactor,
    PlotableFormater,
    PositionMask,
    SeqBuilder,
    SeqEntry,
    SeqEntryReader,
    Writer,
    fragment_span,
    load_bed,
    load_fasta,
    window_median,
)


def _norm_stats(ses, min_distance, window=0):
    return NormFactor.normStatsFromDepths(
        *NormFactor.perScgDepths(ses, min_distance, window)
    )


def test_computeNormalization():
    ses = [SeqEntry("t", [10] * 10, [], [], []), SeqEntry("t", [2] * 10, [], [], [])]
    nf = _norm_stats(ses, 0)[0]
    assert nf == 6, "test1"

    # median-of-medians: SCG1 median=10, SCG2 median=2, median-of-[10,2]=(10+2)/2=6
    ses = [
        SeqEntry("t", [1, 10, 10, 10, 10, 10, 1], [], [], []),
        SeqEntry("t", [1, 2, 2, 2, 2, 2, 1], [], [], []),
    ]
    nf = _norm_stats(ses, 0)[0]
    assert nf == 6, "test2"


def test_computeNormalization_insufficient_coverage_reports_zero_percentage():
    # at very low depth, a gene can have >=50% zero-coverage positions purely by
    # chance (Poisson zero-inflation), which drives the median -- and thus the
    # overall factor -- to 0. The error should call this out as insufficient
    # coverage, with how much of the gene has zero depth, not a bare division-by-zero.
    se = SeqEntry("t", [0, 0, 0, 0, 1, 1, 1], [], [], [])
    assert np.median(se.cov) == 0

    with pytest.raises(Exception) as excinfo:
        _norm_stats([se], 0)[0]

    msg = str(excinfo.value)
    assert "insufficient coverage" in msg.lower()
    assert "57.1%" in msg  # 4 of 7 positions have zero depth


def test_computeNormalization_all_scgs_truly_uncovered_reports_100_percent():
    # if every single-copy gene genuinely has zero reads everywhere, the error
    # should reflect that plainly as 100% zero coverage.
    ses = [SeqEntry("t", [0] * 10, [], [], []), SeqEntry("t", [0] * 5, [], [], [])]

    with pytest.raises(Exception) as excinfo:
        _norm_stats(ses, 0)[0]

    msg = str(excinfo.value)
    assert "insufficient coverage" in msg.lower()
    assert "100.0%" in msg


def test_computeNormalization_end_distance_trims_before_median():
    # contig edges often carry distorted coverage (assembly/mapping artifacts), so
    # end-distance trimming must be applied before computing the per-gene median.
    se = SeqEntry("t", [0, 0, 1, 1, 1, 1, 0, 0], [], [], [])

    nf_no_trim = _norm_stats([se], 0)[0]
    assert nf_no_trim == 0.5  # untrimmed median of [0,0,1,1,1,1,0,0]

    nf_trimmed = _norm_stats([se], 2)[0]
    assert nf_trimmed == 1.0  # after trimming 2 positions off each end: [1,1,1,1]


def test_window_median_low_depth_not_stuck_on_integers():
    # Poisson depth with mean 2.5: per-position depths are small integers, so the
    # plain median is stuck at 2 (-20 %); the median of 250 bp window means is not.
    cov = np.random.default_rng(1).poisson(2.5, 5000)
    assert np.median(cov) == 2
    assert window_median(cov, 0) == np.median(cov)  # --window 0 = old median
    assert abs(window_median(cov, 250) - 2.5) < 0.1

    ses = [
        SeqEntry("a_scg", list(cov), [], [], []),
        SeqEntry("b_scg", list(cov), [], [], []),
    ]
    assert _norm_stats(ses, 100, 0)[0] == 2
    assert abs(_norm_stats(ses, 100, 250)[0] - 2.5) < 0.1


def test_window_median_edges():
    assert (
        window_median([0, 1, 1, 4], 250) == 1.5
    )  # shorter than one window: plain mean
    # window means 1 and 6.5; the last window [1] is shorter than half a window and dropped
    assert window_median([0, 0, 2, 2, 4, 4, 9, 9, 1], 4) == 3.75
    # last window [1, 1] is half a window and kept: median of [1, 6.5, 1]
    assert window_median([0, 0, 2, 2, 4, 4, 9, 9, 1, 1], 4) == 1.0
    # repeat covering less than half of the windows does not shift the result
    assert window_median([1] * 750 + [50] * 250, 250) == 1.0


def test_covstat():
    se = SeqEntry(
        "t",
        [0, 2, 2, 2, 2, 2, 1, 2, 3, 2, 2, 0],
        [99, 5, 5, 5, 6, 4, 5, 5, 5, 5, 5, 99],
        [],
        [],
    )
    cs = NormFactor.getCovStat(se, 1, 10)

    assert cs[0] == 2
    assert cs[1] == 1
    assert cs[2] == 3
    assert cs[3] == 5
    assert cs[4] == 4
    assert cs[5] == 6


def test_covstat_does_not_mutate_se_cov():
    # se.cov/ambcov are numpy arrays once loaded via SeqEntry.parse; slicing them
    # yields a view, so NormFactor._getCovTriplet must sort a copy, not the view,
    # or it silently reorders se.cov in place.
    cov = np.array([0, 2, 2, 2, 2, 2, 1, 2, 3, 2, 2, 0], dtype=np.float64)
    ambcov = np.array([99, 5, 5, 5, 6, 4, 5, 5, 5, 5, 5, 99], dtype=np.float64)
    cov_before = cov.copy()
    ambcov_before = ambcov.copy()
    se = SeqEntry("t", cov, ambcov, [], [])
    NormFactor.getCovStat(se, 1, 10)
    assert (se.cov == cov_before).all()
    assert (se.ambcov == ambcov_before).all()


def test_seqentryreader_need_ambcov_false_skips_ambcov():
    se_in = SeqEntry("chr1", [1.0, 2.0, 3.0], [9.0, 9.0, 9.0], [], [])
    so_text = str(se_in) + "\n"

    reader = SeqEntryReader(StringIO(so_text), need_ambcov=False)
    entries = list(reader)

    assert len(entries) == 1
    se = entries[0]
    assert list(se.cov) == [1.0, 2.0, 3.0]
    assert se.ambcov is None


def test_normalize():
    s = SNP("chr1", 1, "A", 5, 6, 7, 1)
    sn = s.normalize(2.0)
    assert sn.ref == "chr1"
    assert sn.pos == 1
    assert sn.refc == "A"
    assert sn.ac == 2.5
    assert sn.tc == 3
    assert sn.cc == 3.5
    assert sn.gc == 0.5

    id = Indel("chr2", "ins", 5, 2, 11)
    idn = id.normalize(2.0)
    assert idn.ref == "chr2"
    assert idn.type == "ins"
    assert idn.pos == 5
    assert idn.count == 5.5
    assert idn.length == 2

    deli = Indel("chr3", "del", 5, 2, 20)
    de = deli.normalize(5.0)
    assert de.ref == "chr3"
    assert de.type == "del"
    assert de.pos == 5
    assert de.count == 4
    assert de.length == 2

    id = Indel("chr2", "ins", 5, 2, 11)
    deli = Indel("chr3", "del", 5, 2, 20)
    s = SNP("chr1", 1, "A", 5, 6, 7, 1)
    se = SeqEntry("te1", [5, 6, 6, 4, 2], [2, 3, 4, 6, 1], [s], [id, deli])
    sn = se.normalize(2)
    assert sn.cov[0] == 2.5
    assert sn.cov[1] == 3
    assert sn.cov[4] == 1
    assert sn.ambcov[0] == 1
    assert sn.ambcov[1] == 1.5
    assert sn.ambcov[4] == 0.5
    assert sn.ambcov[3] == 3
    assert sn.snplist[0].ac == 2.5
    assert sn.indellist[0].count == 5.5
    assert sn.indellist[1].count == 10


def test_getSNP():
    sb = SeqBuilder("AAATTTCCCGGG", "hans", 5)
    sb.add_read(0, "3M", 5, "AAT")
    sb.add_read(0, "3M", 5, "AAT")
    sb.add_read(0, "3M", 5, "TAT")
    sb.add_read(0, "3M", 5, "TCT")
    se = sb.toSeqEntry(2, 0.1, 2, 0.1)

    assert len(se.snplist) == 2
    assert se.snplist[0].pos == 0
    assert se.snplist[0].ac == 2
    assert se.snplist[0].tc == 2
    assert se.snplist[1].pos == 2
    assert se.snplist[1].ac == 0
    assert se.snplist[1].tc == 4


def test_getInsertion():
    sb = SeqBuilder("AAATTTCCCGGG", "hans", 5)
    # 123456---789012
    # 012345---678901 0-based = (6,3) insertions
    # AAATTT---CCCGGG
    #    TTTAAACCC
    sb.add_read(3, "3M3I3M", 5, "TTTAAACCC")
    sb.add_read(3, "3M3I3M", 5, "TTTAAACCC")
    se = sb.toSeqEntry(2, 0.1, 2, 0.1)

    assert len(se.indellist) == 1
    assert se.indellist[0].pos == 6
    assert se.indellist[0].length == 3
    assert se.indellist[0].count == 2
    assert se.indellist[0].type == "ins"


def test_getDeletion():
    sb = SeqBuilder("AAATTTCCCGGG", "hans", 5)
    # 123456890123
    # 012345678901.  0-based = (6,3) deletion
    # AAATTTCCCGGG
    #    TTT---AAA
    sb.add_read(3, "3M3D3M", 5, "TTTAAA")
    sb.add_read(2, "4M3D3M", 5, "TTTTAAA")
    sb.add_read(3, "3M3D3M", 5, "TTTAAC")
    se = sb.toSeqEntry(2, 0.1, 2, 0.1)

    assert len(se.indellist) == 1
    assert se.indellist[0].pos == 6
    assert se.indellist[0].length == 3
    assert se.indellist[0].count == 3
    assert se.indellist[0].type == "del"


def test_Seq_Builder_add():
    # 012345678901
    # AAATTTCCCGGG
    # AAA
    # TTT
    sb = SeqBuilder("AAATTTCCCGGG", "hans", 5)
    sb.add_read(0, "3M", 4, "ACC")
    sb.add_read(0, "3M", 5, "TGG")

    assert sb.covar[0] == 2
    assert sb.ambcovar[0] == 1
    assert sb.covar[1] == 2
    assert sb.ambcovar[1] == 1
    assert sb.covar[2] == 2
    assert sb.ambcovar[2] == 1
    assert sb.covar[3] == 0
    assert sb.ambcovar[3] == 0
    assert sb.snpar[0][0] == 1
    assert sb.snpar[0][1] == 1

    # 123456---789012
    # 012345---678901
    # AAATTT---CCCGGG
    #    TTTAAACCC
    sb.add_read(3, "3=3I3X", 5, "TTTAAACCC")
    assert sb.covar[3] == 1
    assert sb.covar[4] == 1
    assert sb.covar[5] == 1
    assert sb.covar[6] == 1
    assert sb.covar[7] == 1
    assert sb.covar[8] == 1
    assert sb.covar[9] == 0
    assert sb.snpar[3][1] == 1
    assert sb.snpar[6][0] == 0
    assert sb.snpar[6][2] == 1
    assert list(sb.inscol) == [(6, 3)], f"got {sb.inscol}"

    # 123456---789012
    # 012345---678901
    # AAATTTCCCGGG
    #    TTT---AAA
    sb.add_read(3, "3M3D3M", 5, "TTTAAA")
    assert sb.covar[3] == 2
    assert sb.covar[4] == 2
    assert sb.covar[5] == 2
    assert sb.covar[6] == 1
    assert sb.covar[7] == 1
    assert sb.covar[8] == 1
    assert sb.covar[9] == 1
    assert sb.covar[10] == 1
    assert sb.covar[11] == 1
    assert list(sb.delcol) == [(6, 3)], f"got {sb.delcol}"

    sb.add_read(11, "3M", 5, "TTT")


def test_Seq_Builder_init():
    sb = SeqBuilder("AAATTTCCCGGG", "hans", 5)
    assert sb.seq == "AAATTTCCCGGG", "sequence"
    assert sb.seqname == "hans", "seqname"
    assert sb.minmapq == 5, "minmapq"
    assert len(sb.covar) == 12, "length of covar"
    assert len(sb.ambcovar) == 12, "length of ambcovar"
    assert len(sb.snpar) == 12, "length of snpar"
    assert len(sb.inscol) == 0, "length of inscol"
    assert len(sb.delcol) == 0, "length of delcol"


def test_fasta_loader():
    test_content = """>seq1 some description
ACGTACGT
GCTA
>seq2
NNNNNNNNNN
>seq3 empty sequence

>seq4
ATGCATGCATGC
"""

    result = load_fasta(StringIO(test_content))

    expected = {
        "seq1": "ACGTACGTGCTA",
        "seq2": "NNNNNNNNNN",
        "seq3": "",
        "seq4": "ATGCATGCATGC",
    }

    assert len(result) == 4, f"Expected 4 sequences, got {len(result)}"
    assert "seq3" in result, "Missing empty sequence entry"
    assert result["seq3"] == "", "Empty sequence should be empty string"
    assert result == expected, "Dictionary content doesn't match expected"


def test_convert_to_portable():
    se = SeqEntry("tr1", [], [], [], [])
    se.snplist.append(SNP("t", 100, "A", 2, 3, 4, 0))
    sl = PlotableFormater.prepareSNPForPrint(se, "tamtam", {})

    assert len(sl) == 2
    assert sl[0][3] == "101"  # conversion 100->101 R is 1-based
    assert sl[0][6] == "3"
    assert sl[1][3] == "101"  # conversion 100->101 R is 1-based
    assert sl[1][6] == "4"

    se = SeqEntry("tr1", [], [], [], [])
    se.indellist.append(Indel("t", "ins", 200, 3, 10))
    ins = PlotableFormater.prepareIndelForPrint(se, "tamtam", {})
    assert len(ins) == 1
    # conversion of 200 -> 200 (position is now one position before insertion;
    # instead of 1 position after insertion)
    assert ins[0][3] == "200"

    se = SeqEntry("tr1", [i for i in range(1000, 1400)], [], [], [])
    se.indellist.append(Indel("t", "del", 300, 10, 20))
    dele = PlotableFormater.prepareIndelForPrint(se, "tamtam", {})
    assert len(dele) == 1
    assert (
        dele[0][3] == "300"
    )  # conversion of 300 -> 300 (first coordinate before deletion, 1-based)
    assert (
        dele[0][4] == "311"
    )  # conversion of 310 -> 311 (first coordinate after deletion, 1-based)

    cov = PlotableFormater.prepareCoveragForPrint("hans", [20, 30], "sepp", "cov")
    assert len(cov) == 4
    assert cov[0][3] == "1"
    assert cov[3][3] == "2"


def test_filter_portable():
    se = SeqEntry("tr1", [], [], [], [])
    se.snplist.append(SNP("t", 11, "A", 2, 3, 0, 0))
    se.snplist.append(SNP("t", 12, "A", 2, 3, 0, 0))
    se.snplist.append(SNP("t", 13, "A", 2, 3, 0, 0))
    sl = PlotableFormater.prepareSNPForPrint(se, "tamtam", {12: True})

    assert len(sl) == 2
    assert sl[0][3] == "12"  # 11 +1 (remember conversion from 0-based to 1-based)
    assert sl[1][3] == "14"  # 13+1; hence 12+1 should be missing

    se = SeqEntry("tr1", [], [], [], [])
    se.indellist.append(Indel("t", "ins", 111, 3, 10))
    se.indellist.append(Indel("t", "ins", 112, 3, 10))
    se.indellist.append(Indel("t", "ins", 113, 3, 10))
    ins = PlotableFormater.prepareIndelForPrint(se, "tamtam", {112: True})
    assert len(ins) == 2
    assert ins[0][3] == "111"
    assert ins[1][3] == "113"


def test_load_bed_half_open(tmp_path):
    # BED is 0-based, half-open [start, end): "chr1 10 20" covers positions 10..19, not 20
    bed = tmp_path / "mask.bed"
    bed.write_text("chr1\t10\t20\n")

    result = load_bed(str(bed))

    assert 9 not in result["chr1"]
    assert 10 in result["chr1"]
    assert 19 in result["chr1"]
    assert 20 not in result["chr1"]


def test_load_bed_none_path_returns_empty():
    result = load_bed(None)
    assert 0 not in result["anything"]


def test_load_bed_skips_comments_and_headers(tmp_path):
    bed = tmp_path / "mask.bed"
    bed.write_text("# comment\ntrack name=x\nbrowser position chr1\nchr1\t0\t2\n")

    result = load_bed(str(bed))

    assert result["chr1"].intervals() == [(0, 2)]


def test_position_mask_merges_overlaps_and_handles_huge_ranges():
    m = PositionMask([(5, 10), (8, 12), (12, 15), (100, 100), (0, 2_000_000_000)])
    assert m.intervals() == [(0, 2_000_000_000)]
    m = PositionMask([(5, 10), (8, 12), (20, 21)])
    assert [i for i in range(25) if i in m] == [5, 6, 7, 8, 9, 10, 11, 20]
    assert m.array(8) == [False] * 5 + [True] * 3


def test_getInsertion_at_position_zero():
    # insertion right at the start of the contig: no reference base precedes it,
    # so coverage lookup must not wrap around to the last base via covar[-1]
    sb = SeqBuilder("AAATTTCCCGGG", "hans", 5)
    sb.add_read(0, "3I3M", 5, "GGGAAA")
    sb.add_read(0, "3I3M", 5, "GGGAAA")
    se = sb.toSeqEntry(2, 0.1, 2, 0.1)

    assert len(se.indellist) == 1
    assert se.indellist[0].pos == 0
    assert se.indellist[0].type == "ins"
    assert se.indellist[0].count == 2


def test_getDeletion_at_position_zero():
    # deletion right at the start of the contig: coverage lookup must use covar[0]
    # (real local depth from other reads), not wrap around to covar[-1] (the
    # unrelated last base of the contig, which is 0 here and would otherwise
    # cause this valid deletion to be silently dropped)
    sb = SeqBuilder("AAATTTCCCGGG", "hans", 5)
    sb.add_read(0, "1M", 5, "A")
    sb.add_read(0, "1M", 5, "A")
    sb.add_read(0, "1M", 5, "A")
    sb.add_read(0, "2D3M", 5, "TTT")
    sb.add_read(0, "2D3M", 5, "TTT")
    se = sb.toSeqEntry(2, 0.1, 2, 0.1)

    assert sb.covar[-1] == 0  # last base of contig is untouched by any read
    assert len(se.indellist) == 1
    assert se.indellist[0].pos == 0
    assert se.indellist[0].type == "del"
    assert se.indellist[0].count == 2


def test_prepareIndelForPrint_deletion_at_position_zero():
    # startpos==0 must read cov[0], not wrap around to the last element of cov
    se = SeqEntry("tr1", [i for i in range(1000, 1400)], [], [], [])
    se.indellist.append(Indel("t", "del", 0, 10, 20))

    dele = PlotableFormater.prepareIndelForPrint(se, "tamtam", {})

    assert len(dele) == 1
    assert dele[0][5] == "1000.0"  # startcov must be cov[0], not cov[-1] (1399.0)


def _snps_at(ref, bases, mc, mf):
    """SNPs called at position 0 from one-base reads, as (pos, refc)."""
    b = SeqBuilder(ref + "AA", "t", 5)
    for x in bases:
        b.add_read(0, "1M", 60, x)
    return [(s.pos, s.refc) for s in b.toSeqEntry(mc, mf, 3, 0.01).snplist]


@pytest.mark.parametrize(
    "ref,bases,mc,mf,want",
    [
        ("A", "", 1, 0.1, []),  # no coverage
        ("A", "T" * 5 + "A" * 5, 2, 0.1, [(0, "A")]),  # count and frequency met
        ("A", "T" + "A" * 99, 1, 0.5, []),  # below the frequency
        ("A", "T" * 4 + "A" * 96, 5, 0.01, []),  # below the count
        ("A", "A" * 50, 1, 0.1, []),  # the reference base is never a SNP
        ("A", "T" * 3 + "A" * 27, 3, 0.1, [(0, "A")]),  # 3/30 is exactly 0.1
        ("N", "A" * 5, 5, 0.1, [(0, "N")]),  # N reference: every base is an allele
        ("A", "N" * 10 + "T", 1, 0.1, []),  # N reads count in depth: 1/11 < 0.1
    ],
)
def test_snp_call_thresholds(ref, bases, mc, mf, want):
    assert _snps_at(ref, bases, mc, mf) == want


def test_writer_writes_to_file(tmp_path):
    p = tmp_path / "out.txt"
    w = Writer(str(p))
    w.write("hello")
    w.write("world")
    w.__exit__(None, None, None)

    assert p.read_text() == "hello\nworld\n"


def test_writer_writes_to_stdout_when_no_outfile(capsys):
    w = Writer(None)
    w.write("hello")

    assert capsys.readouterr().out == "hello\n"


def test_writer_usable_as_context_manager(tmp_path):
    p = tmp_path / "out.txt"
    with Writer(str(p)) as w:
        w.write("hello")

    assert p.read_text() == "hello\n"
    assert w.file_handle is None  # closed on exit


def _file_factor(path):
    scgs = [se for se in SeqEntryReader(path) if se.seqname.endswith("_scg")]
    if not scgs:
        raise Exception("no SCGs")
    return _norm_stats(scgs, 0)[0]


def test_getNormalizationFactor_reads_scgs_from_file(tmp_path):
    se1 = SeqEntry("contig1_scg", [10.0] * 10, [1.0] * 10, [], [])
    se2 = SeqEntry("contig2_scg", [2.0] * 10, [1.0] * 10, [], [])
    se3 = SeqEntry(
        "contig3", [100.0] * 10, [1.0] * 10, [], []
    )  # not a SCG, must be ignored
    content = "\n".join(str(se) for se in (se1, se2, se3)) + "\n"
    p = tmp_path / "in.so"
    p.write_text(content)

    nf = _file_factor(str(p))

    assert nf == 6  # mean of medians 10 and 2


def test_getNormalizationFactor_no_scg_suffix_match_raises(tmp_path):
    se1 = SeqEntry("contig1", [10.0] * 5, [1.0] * 5, [], [])
    p = tmp_path / "in.so"
    p.write_text(str(se1) + "\n")

    with pytest.raises(Exception):
        _file_factor(str(p))


def test_seqentryreader_reads_gzip_file(tmp_path):
    se_in = SeqEntry("chr1", [1.0, 2.0], [3.0, 4.0], [], [])
    p = tmp_path / "in.so.gz"
    with gzip.open(p, "wt") as f:
        f.write(str(se_in) + "\n")

    entries = list(SeqEntryReader(str(p)))

    assert len(entries) == 1
    assert entries[0].seqname == "chr1"
    assert list(entries[0].cov) == [1.0, 2.0]


def test_applyMask_masks_ymax_and_localmask_without_mutating_inputs():
    cov = [5, 10, 3, 20]
    ambcov = [1, 2, 3, 4]
    localmask = PositionMask([(1, 2)])
    cov_before, ambcov_before, localmask_before = (
        list(cov),
        list(ambcov),
        localmask.intervals(),
    )

    new_cov, new_ambcov, mcov, mask = PlotableFormater.applyMask(
        cov, ambcov, localmask, ymax=15
    )

    assert new_cov == [5, 0, 3, 0]
    assert new_ambcov == [1, 0, 3, 0]
    assert mcov == [0, 10, 0, 15]
    assert mask.intervals() == [
        (1, 2),
        (3, 4),
    ]  # position 3 newly masked for exceeding ymax
    # inputs must be untouched
    assert cov == cov_before
    assert ambcov == ambcov_before
    assert localmask.intervals() == localmask_before


def test_prepareForPrint_does_not_mutate_se_or_tomask():
    se = SeqEntry("chr1", [5.0, 25.0], [1.0, 2.0], [], [])
    tomask = {"chr1": PositionMask()}

    lines = PlotableFormater.prepareForPrint(se, "s1", tomask, ymax=15, bin_size=1)

    assert se.cov == [5.0, 25.0]
    assert se.ambcov == [1.0, 2.0]
    assert tomask["chr1"].intervals() == []
    assert len(lines) > 0


def test_pivot_to_wide_zero_cn_min():
    """cn_min == 0 must give NaN log2FC, not ZeroDivisionError (object dtype too)."""
    import pandas as pd

    from compare_covstats import pivot_to_wide

    rows = []
    for seqid, covs in [("s1", ["0.0", "3.0"]), ("s2", ["2.0", "4.0"])]:
        for sample, cov in zip(("A", "B"), covs):
            rows.append(
                {
                    "seqid": seqid,
                    "sampleid": sample,
                    "seq_len": 100,
                    "median_cov": cov,
                    "mad_cov": 1.0,
                    "cv_cov": 0.3,
                    "max_cov": 5.0,
                    "breadth_cov": 0.9,
                    "n_snps": 1,
                    "snp_density": 1.0,
                    "median_alt": 1.0,
                }
            )
    long_df = pd.DataFrame(rows)
    long_df["median_cov"] = long_df["median_cov"].astype(object)

    wide, samples = pivot_to_wide(long_df)
    assert samples == ["A", "B"]
    by_seq = wide.set_index("seqid")
    assert np.isnan(by_seq.loc["s1", "cn_log2fc"]), "cn_min==0 -> NaN"
    assert by_seq.loc["s1", "cn_abs"] == 3.0
    assert by_seq.loc["s2", "cn_log2fc"] == 1.0


def test_covstats_breadth_and_missing_column():
    """breadth_cov = fraction of positions covered; older files without it still pivot."""
    import pandas as pd

    from compare_covstats import pivot_to_wide

    rows = [
        {
            "seqid": "s1",
            "sampleid": s,
            "seq_len": 10,
            "median_cov": 2.0,
            "mad_cov": 0.0,
            "cv_cov": 0.0,
            "max_cov": 2.0,
            "breadth_cov": b,
            "n_snps": 1,
            "snp_density": 1.0,
            "median_alt": 1.0,
        }
        for s, b in (("A", 1.0), ("B", 0.5))
    ]
    long_df = pd.DataFrame(rows)

    wide, _ = pivot_to_wide(long_df)
    assert wide.loc[0, "breadth_cov__A"] == 1.0
    assert wide.loc[0, "breadth_cov__B"] == 0.5

    # a stats file written before breadth_cov existed must not raise
    wide_old, _ = pivot_to_wide(long_df.drop(columns=["breadth_cov"]))
    assert "breadth_cov__A" not in wide_old.columns
    assert wide_old.loc[0, "median_cov__A"] == 2.0


def test_add_flags_gainloss():
    """Whole-sequence gain/loss: 0 -> n is invisible to CN_FC (NaN log2FC) and to CN_ABS below its threshold."""
    import pandas as pd

    from compare_covstats import add_flags

    wide = pd.DataFrame(
        {
            "seqid": ["absent", "present_both", "low_gain"],
            "cn_min": [0.0, 2.0, 0.0],
            "cn_max": [2.0, 4.0, 0.5],
            "cn_abs": [2.0, 2.0, 0.5],
            "cn_log2fc": [np.nan, 1.0, np.nan],
        }
    )

    flagged = add_flags(
        wide, cn_fc_threshold=2, cn_abs_threshold=10, cn_gainloss_threshold=1
    )
    by_seq = flagged.set_index("seqid")

    assert by_seq.loc["absent", "flag"] == "CN_GAINLOSS"
    assert (
        by_seq.loc["present_both", "flag"] == ""
    )  # cn_min > 0, no gain/loss from zero
    assert by_seq.loc["low_gain", "flag"] == ""  # cn_max below --cn-gainloss


def test_covstats_median_cov_uses_window(tmp_path):
    from so2covstats import compute_stats

    cov = np.random.default_rng(1).poisson(2.5, 5000).astype(float)
    p = tmp_path / "in.so"
    p.write_text(str(SeqEntry("te1", cov, cov, [], [])) + "\n")

    assert compute_stats(p, "s", 0).loc[0, "median_cov"] == 2.0  # old median
    assert abs(compute_stats(p, "s", 250).loc[0, "median_cov"] - 2.5) < 0.1


def test_depth_class_bounds():
    from modules import depth_class

    assert (
        depth_class(0.99) == "<1x"
        and depth_class(1) == "1-3x"
        and depth_class(3) == ">=3x"
    )


def test_norm_stats_returns_depth_and_zero_fraction():
    ses = [
        SeqEntry(f"g{i}_scg", np.array([0.0, 2.0, 2.0, 2.0]), np.zeros(4), [], [])
        for i in range(3)
    ]
    factor, n_scg, zero_frac = _norm_stats(ses, 0, 0)
    assert factor == 2 and n_scg == 3 and zero_frac == 0.25


def test_covstats_bootstrap_interval(tmp_path):
    from so2covstats import compute_stats

    rng = np.random.default_rng(0)
    lines = []
    for i in range(5):
        lines.append(
            f"g{i}_scg\tcov\t" + " ".join(str(v) for v in rng.poisson(1.0, 2000))
        )
        lines.append(f"g{i}_scg\tambcov\t" + " ".join(["0"] * 2000))
    for name, n in (("te", 3000), ("short", 300)):
        lines.append(f"{name}\tcov\t" + " ".join(str(v) for v in rng.poisson(4.0, n)))
        lines.append(f"{name}\tambcov\t" + " ".join(["0"] * n))
    p = tmp_path / "x.so"
    p.write_text("\n".join(lines) + "\n")
    st = compute_stats(p, "s", 250, bootstrap=200).set_index("seqid")
    assert st.loc["te", "cn_lo"] < st.loc["te", "median_cov"] < st.loc["te", "cn_hi"]
    assert 3 < st.loc["te", "cn_lo"] and st.loc["te", "cn_hi"] < 5.5
    assert np.isnan(st.loc["short", "cn_lo"])  # fewer than 3 windows
    assert (
        "cn_lo" not in compute_stats(p, "s", 250).columns
    )  # off by default in the function


def test_computeNormalization_one_spiked_scg_does_not_move_factor():
    # one SCG with spikes in 57% of its 250 bp windows has a window median of ~1000x
    # while its position median is ~5x; it must not drag the factor to ~50x.
    rng = np.random.default_rng(1)
    ses = [SeqEntry("t", rng.poisson(5, 7000).tolist(), [], [], []) for _ in range(19)]
    bad = rng.poisson(5, 7000).astype(float)
    for w in rng.choice(28, 16, replace=False):
        s = w * 250 + int(rng.integers(0, 125))
        bad[s : s + 125] = 2300
    ses.append(SeqEntry("t", bad.tolist(), [], [], []))
    nf = _norm_stats(ses, 0, 250)[0]
    assert 4 < nf < 7


# ---------------------------------------------------------------- GC correction


def _mosaic(rng, gcs, block=200):
    """Random sequence built from blocks with the given GC fractions."""
    out = []
    for g in gcs:
        p = [(1 - g) / 2, g / 2, g / 2, (1 - g) / 2]
        out.append("".join(rng.choice(list("ACGT"), size=block, p=p)))
    return "".join(out)


def _simulate(rng, seqs, bias, n, L=60):
    """Fragments of length L placed uniformly per bp, kept with probability bias(gc)."""
    names = list(seqs)
    lens = np.array([len(seqs[k]) - L for k in names], dtype=float)
    pres = {k: GCModel.prefix(v) for k, v in seqs.items()}
    out = []
    while len(out) < n:
        k = names[rng.choice(len(names), p=lens / lens.sum())]
        st = int(rng.integers(0, len(seqs[k]) - L))
        gc = GCModel.span_gc(pres[k], st, st + L)
        if gc is not None and rng.random() < bias(gc):
            out.append((k, st, st + L))
    return out, pres


def _median_ratio(seqs, frags, model, L=60):
    covs = {}
    for k, v in seqs.items():
        b = SeqBuilder(v, k, 0)
        pre = GCModel.prefix(v)
        for name, st, en in frags:
            if name == k:
                w = 1.0 if model is None else model.weight(GCModel.span_gc(pre, st, en))
                b.add_read(st, f"{L}M", 60, v[st:en], w)
        covs[k] = np.median(np.asarray(b.covar)[L:-L])
    return covs["feat"] / covs["gene_scg"]


def test_gcmodel_corrects_at_rich_feature():
    # SCG spans GC 0.25-0.70; feature is AT-rich and single copy. Depth rises steeply with GC,
    # as in the wolf: uncorrected the feature reads low, corrected it reads ~1.
    rng = np.random.default_rng(7)
    seqs = {
        "gene_scg": _mosaic(rng, np.linspace(0.25, 0.70, 150)),
        "feat": _mosaic(rng, [0.30] * 20),
    }

    def bias(gc):
        return min(1.0, 0.1 + 1.8 * max(gc - 0.2, 0))

    frags, pres = _simulate(rng, seqs, bias, 40000)
    model = GCModel().fit(
        {"gene_scg": pres["gene_scg"]}, [f for f in frags if f[0] == "gene_scg"]
    )
    raw = _median_ratio(seqs, frags, None)
    cor = _median_ratio(seqs, frags, model)
    assert raw < 0.6, raw
    assert abs(cor - 1.0) < 0.12, cor


def test_gcmodel_no_bias_gives_weights_near_one():
    rng = np.random.default_rng(3)
    seqs = {"gene_scg": _mosaic(rng, np.linspace(0.30, 0.65, 150))}
    frags, pres = _simulate(rng, seqs, lambda gc: 1.0, 30000)
    model = GCModel().fit(pres, frags)
    w = [model.weight(g) for g in (0.35, 0.45, 0.55, 0.62)]
    assert all(abs(x - 1) < 0.15 for x in w), w


def test_gcmodel_unsupported_bins_get_weight_one_and_weights_are_capped():
    rng = np.random.default_rng(5)
    seqs = {"gene_scg": _mosaic(rng, np.linspace(0.40, 0.60, 100))}
    frags, pres = _simulate(rng, seqs, lambda gc: 0.02 if gc < 0.45 else 1.0, 20000)
    model = GCModel(max_weight=5.0).fit(pres, frags)
    assert not model.supported[int(0.10 / 0.02)]
    assert model.weight(0.10) == 1.0  # no SCG support: not corrected
    assert max(model.weight(g) for g in np.arange(0, 1, 0.02)) <= 5.0


def test_gcmodel_masked_span_gets_weight_one():
    pre = GCModel.prefix("ACGT" * 10 + "N" * 40)
    assert GCModel.span_gc(pre, 40, 80) is None
    assert GCModel.span_gc(pre, 0, 40) == 0.5
    m = GCModel()
    m.factor = np.full(m.nbins, 0.5)
    m.supported = np.ones(m.nbins, dtype=bool)
    assert m.weight(None) == 1.0 and m.weight(0.5) == 2.0


def test_gcmodel_no_scg_reads_raises():
    with pytest.raises(Exception, match="no usable reads"):
        GCModel().fit({"x_scg": GCModel.prefix("ACGT" * 50)}, [])


def test_seqbuilder_weight_scales_coverage_not_snp_frequency():
    ref = "AAAAAAAAAA"
    b = SeqBuilder(ref, "s", 5)
    for _ in range(5):
        b.add_read(0, "10M", 60, "AAAAATAAAA", 2.0)
    for _ in range(5):
        b.add_read(0, "10M", 60, "AAAAAAAAAA", 2.0)
    se = b.toSeqEntry(mcsnp=3, mfsnp=0.4, mcindel=3, mfindel=0.1)
    assert se.cov[5] == 20.0
    assert b.rawcovar[5] == 10
    assert len(se.snplist) == 1  # 5 of 10 reads, frequency 0.5, not 5 of 20


def test_fragment_span_merged_and_pairs():
    from types import SimpleNamespace as R

    single = R(
        is_paired=False,
        is_proper_pair=False,
        template_length=0,
        reference_start=10,
        reference_end=70,
    )
    assert fragment_span(single) == (10, 70, True)
    left = R(
        is_paired=True,
        is_proper_pair=True,
        template_length=300,
        reference_start=100,
        reference_end=250,
        next_reference_start=250,
    )
    right = R(
        is_paired=True,
        is_proper_pair=True,
        template_length=-300,
        reference_start=250,
        reference_end=400,
        next_reference_start=100,
    )
    assert fragment_span(left) == (100, 400, True)
    assert fragment_span(right) == (100, 400, False)


def test_gcmodel_ignores_multicopy_stretch_in_an_scg():
    # one SCG carries a 400 bp stretch with 40x the reads (as 16541at33554 in dog); without
    # masking its GC bin would dominate. With masking, no-bias weights stay near 1.
    rng = np.random.default_rng(11)
    seqs = {
        "a_scg": _mosaic(rng, np.linspace(0.30, 0.65, 100)),
        "b_scg": _mosaic(rng, [0.50] * 30),
    }
    frags, pres = _simulate(rng, seqs, lambda gc: 1.0, 20000)
    frags += [
        ("b_scg", int(s), int(s) + 60)
        for s in rng.integers(2000, 2340, 40 * 400 // 60 * 30)
    ]
    model = GCModel().fit(pres, frags)
    assert model.n_masked_fragments > 5000
    w = [model.weight(g) for g in (0.35, 0.45, 0.50, 0.55, 0.62)]
    assert all(abs(x - 1) < 0.2 for x in w), w


def test_gcmodel_skips_when_too_few_scg_reads():
    rng = np.random.default_rng(13)
    seqs = {"gene_scg": _mosaic(rng, np.linspace(0.30, 0.65, 100))}
    frags, pres = _simulate(rng, seqs, lambda gc: 0.2 + gc, 1000)
    m = GCModel(min_fragments=5000).fit(pres, frags)
    assert m.skipped and m.weight(0.3) == 1.0 and m.weight(0.6) == 1.0
    assert "skipped" in m.summary()


def test_gcmodel_smoothing_keeps_unbiased_edge_near_one():
    # GC-rich SCGs (as human BUSCO genes) with a thin AT-rich tail; unbiased reads. Independent
    # bins swing at the thin edge (weights off by > 0.15); the smoothed curve stays within 0.1.
    rng = np.random.default_rng(27)
    seqs = {
        "gene_scg": _mosaic(
            rng, list(np.linspace(0.50, 0.72, 140)) + [0.36] * 2 + [0.42] * 2
        )
    }
    frags, pres = _simulate(rng, seqs, lambda gc: 1.0, 6000)
    gcs = (0.30, 0.34, 0.38, 0.42, 0.60)
    raw = GCModel(bandwidth=0.001, min_expected=10, min_fragments=1000).fit(pres, frags)
    m = GCModel(min_fragments=1000).fit(pres, frags)
    assert max(abs(raw.weight(g) - 1) for g in gcs) > 0.15
    assert max(abs(m.weight(g) - 1) for g in gcs) < 0.1
    assert not m.in_support(0.20) and m.in_support(0.60)


def test_gcmodel_tsv_round_trip_keeps_weights():
    rng = np.random.default_rng(17)
    seqs = {"gene_scg": _mosaic(rng, np.linspace(0.30, 0.65, 150))}
    frags, pres = _simulate(rng, seqs, lambda gc: 0.2 + gc, 20000)
    m = GCModel().fit(pres, frags)
    back = GCModel.from_tsv(m.to_tsv())
    assert (back.supported == m.supported).all() and not back.skipped
    for g in np.arange(0.01, 1, 0.02):
        assert abs(back.weight(g) - m.weight(g)) < 1e-3, g


def test_gcmodel_command_fits_regions_and_bam2so_applies_it(tmp_path):
    # genome of two chromosomes; reads only kept with GC-dependent probability. gcmodel learns the
    # curve from a BED region; bam2so --gc-model-in applies it to a library of the same sample.
    import subprocess
    import sys

    pysam = pytest.importorskip("pysam")
    rng = np.random.default_rng(19)
    genome = {
        "chr1": _mosaic(rng, np.linspace(0.25, 0.65, 200)),
        "chr2": _mosaic(rng, [0.30] * 30),
    }
    fa = tmp_path / "g.fa"
    fa.write_text("".join(f">{k}\n{v}\n" for k, v in genome.items()))
    pysam.faidx(str(fa))
    frags, _ = _simulate(
        rng, genome, lambda gc: min(1.0, 0.1 + 1.8 * max(gc - 0.2, 0)), 30000
    )
    hdr = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": k, "LN": len(v)} for k, v in genome.items()],
    }
    unsorted = tmp_path / "u.bam"
    with pysam.AlignmentFile(str(unsorted), "wb", header=hdr) as out:
        for i, (k, st, en) in enumerate(sorted(frags, key=lambda f: (f[0], f[1]))):
            a = pysam.AlignedSegment(out.header)
            a.query_name, a.reference_name, a.reference_start = f"r{i}", k, st
            a.query_sequence, a.cigarstring, a.mapping_quality = (
                genome[k][st:en],
                f"{en - st}M",
                60,
            )
            a.query_qualities = pysam.qualitystring_to_array("I" * (en - st))
            out.write(a)
    bam = tmp_path / "s.bam"
    pysam.sort("-o", str(bam), str(unsorted))
    pysam.index(str(bam))
    bed = tmp_path / "r.bed"
    bed.write_text(f"chr1\t0\t{len(genome['chr1'])}\n")
    src = Path(__file__).resolve().parent.parent / "src"
    tsv = tmp_path / "m.tsv"
    subprocess.run(
        [
            sys.executable,
            str(src / "gcmodel.py"),
            "--infile",
            str(bam),
            "--fasta",
            str(fa),
            "--bed",
            str(bed),
            "--outfile",
            str(tsv),
        ],
        check=True,
    )
    m = GCModel.from_tsv(tsv.read_text())
    assert (
        m.supported[int(0.30 / 0.02)] and m.weight(0.30) > 1.5
    )  # AT-rich DNA under-covered
    so = tmp_path / "s.so"
    subprocess.run(
        [
            sys.executable,
            str(src / "bam2so.py"),
            "--infile",
            str(bam),
            "--fasta",
            str(fa),
            "--gc-model-in",
            str(tsv),
            "--outfile",
            str(so),
        ],
        check=True,
    )
    rows = (tmp_path / "s.so.gcreads.tsv").read_text().splitlines()[1:]
    w = {r.split("\t")[0]: float(r.split("\t")[2]) for r in rows}
    assert w["chr2"] > 1.5 and abs(w["chr1"] - 1) < 0.3, w


def test_computeNormalization_most_scgs_at_zero_raises_clear_error():
    ses = [SeqEntry("t", [0] * 1000, [], [], []) for _ in range(3)] + [
        SeqEntry("t", [5] * 1000, [], [], [])
    ]
    with pytest.raises(Exception, match="Insufficient coverage"):
        _norm_stats(ses, 0, 250)[0]


def test_gcmodel_from_tsv_rejects_garbage():
    for bad in ("", "gc_bin_start\tobserved\n", "a\tb\nnot\ttsv\n"):
        with pytest.raises(ValueError):
            GCModel.from_tsv(bad)


def test_bam2so_gc_model_in_skipped_model_runs_uncorrected(tmp_path):
    import subprocess
    import sys

    pytest.importorskip("pysam")
    fa = tmp_path / "g.fa"
    fa.write_text(">chr1\n" + "ACGT" * 100 + "\n")
    sam = tmp_path / "s.sam"
    sam.write_text(
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:400\n"
        "r1\t0\tchr1\t1\t60\t50M\t*\t0\t0\t" + "ACGT" * 12 + "AC\t" + "I" * 50 + "\n"
    )
    tsv = tmp_path / "m.tsv"
    tsv.write_text(
        "gc_bin_start\tobserved\texpected\tfactor\tweight\tsupported\n"
        + "".join(f"{b * 0.02:.2f}\t0\t0.00\t1.0000\t1.0000\t0\n" for b in range(50))
    )
    src = Path(__file__).resolve().parent.parent / "src"
    so = tmp_path / "s.so"
    r = subprocess.run(
        [
            sys.executable,
            str(src / "bam2so.py"),
            "--infile",
            str(sam),
            "--fasta",
            str(fa),
            "--gc-model-in",
            str(tsv),
            "--outfile",
            str(so),
        ]
    )
    assert r.returncode == 0 and so.exists()
    bad = tmp_path / "bad.tsv"
    bad.write_text("")
    r = subprocess.run(
        [
            sys.executable,
            str(src / "bam2so.py"),
            "--infile",
            str(sam),
            "--fasta",
            str(fa),
            "--gc-model-in",
            str(bad),
            "--outfile",
            str(so),
        ],
        capture_output=True,
    )
    assert r.returncode == 2


def _write_scg_so(path, depths, n=3000, seed=0):
    rng = np.random.default_rng(seed)
    lines = []
    for i, d in enumerate(depths):
        lines.append(f"g{i}_scg\tcov\t" + " ".join(str(v) for v in rng.poisson(d, n)))
        lines.append(f"g{i}_scg\tambcov\t" + " ".join(["0"] * n))
    path.write_text("\n".join(lines) + "\n")


def _normalize(so, out, *extra):
    import subprocess
    import sys

    src = Path(__file__).resolve().parent.parent / "src"
    return subprocess.run(
        [
            sys.executable,
            str(src / "normalize-so.py"),
            "--so",
            str(so),
            "-o",
            str(out),
            *extra,
        ],
        capture_output=True,
        text=True,
    )


def test_normalize_rejects_near_empty_sample_but_writes_report(tmp_path):
    so = tmp_path / "thin.so"
    _write_scg_so(so, [0.16] * 10)
    out = tmp_path / "thin.norm.so"
    r = _normalize(so, out)
    assert r.returncode == 1 and "below --min-depth" in r.stderr
    assert not out.exists()
    assert (tmp_path / "thin.norm.so.report.tsv").exists()
    assert _normalize(so, out, "--min-depth", "0").returncode == 0 and out.exists()


def test_normalize_writes_scg_spread_and_cv(tmp_path):
    so = tmp_path / "ok.so"
    _write_scg_so(so, [4.0, 4.0, 5.0, 6.0, 4.0])
    out = tmp_path / "ok.norm.so"
    assert _normalize(so, out).returncode == 0
    rep = (tmp_path / "ok.norm.so.report.tsv").read_text().splitlines()
    head, vals = rep[0].split("\t"), rep[1].split("\t")
    assert head[-1] == "scg_cv" and 0 < float(vals[-1]) < 0.5
    sp = (tmp_path / "ok.norm.so.scg_spread.tsv").read_text().splitlines()
    assert sp[0] == "scg\tdepth\trelative_depth" and len(sp) == 6


# ---- audit fixes -------------------------------------------------------------------------------


def test_seqbuilder_hard_clip_does_not_shift_read_bases():
    # H is not in the read sequence: 5H10M must read bases 0.. of the sequence, not crash or shift
    ref = "ACGTACGTAC" * 3
    sb = SeqBuilder(ref, "x", 5)
    for _ in range(6):
        sb.add_read(0, "5H10M", 60, "ACGTACGTAC")
    assert sb.toSeqEntry(2, 0.1, 3, 0.01).snplist == []


def test_seqbuilder_lowercase_reference_is_not_all_snps_after_upper():
    # bam2so upper-cases the reference; a lower-case one would make every matching base a SNP
    sb = SeqBuilder(("ACGTACGTAC" * 3).lower(), "x", 5)
    for _ in range(6):
        sb.add_read(0, "10M", 60, "ACGTACGTAC")
    assert (
        len(sb.toSeqEntry(2, 0.1, 3, 0.01).snplist) == 10
    )  # why bam2so must upper-case
    sb = SeqBuilder("ACGTACGTAC" * 3, "x", 5)
    for _ in range(6):
        sb.add_read(0, "10M", 60, "ACGTACGTAC")
    assert sb.toSeqEntry(2, 0.1, 3, 0.01).snplist == []


def test_seqentryreader_ignores_blank_lines():
    se = SeqEntry("a", [1.0, 2.0], [0.0, 0.0], [], [])
    text = str(se) + "\n\n" + str(SeqEntry("b", [3.0], [0.0], [], [])) + "\n\n"
    assert [x.seqname for x in SeqEntryReader(StringIO(text))] == ["a", "b"]


def test_writer_keeps_no_file_after_a_failure(tmp_path):
    p = tmp_path / "o.so"
    with pytest.raises(RuntimeError), Writer(str(p)) as w:
        w.write("partial")
        raise RuntimeError
    assert not p.exists() and not (tmp_path / "o.so.tmp").exists()


def _run(script, *args):
    import subprocess
    import sys

    src = Path(__file__).resolve().parent.parent / "src"
    return subprocess.run(
        [sys.executable, str(src / script), *map(str, args)],
        capture_output=True,
        text=True,
    )


def test_normalize_ignores_exclude_quantile(tmp_path):
    so = tmp_path / "in.so"
    so.write_text(
        "".join(
            str(SeqEntry(n, [4.0] * 300, [0.0] * 300, [], [])) + "\n"
            for n in ("a_scg", "b_scg", "te")
        )
    )
    outs = []
    for q in ("5", "45"):
        out = tmp_path / f"o{q}.so"
        r = _run(
            "normalize-so.py",
            "--so",
            so,
            "--end-distance",
            0,
            "--exclude-quantile",
            q,
            "--outfile",
            out,
        )
        assert r.returncode == 0, r.stderr
        outs.append(out.read_text())
    assert outs[0] == outs[1]


def test_bam2so_rejects_unsorted_input_and_leaves_no_output(tmp_path):
    pytest.importorskip("pysam")
    fa = tmp_path / "g.fa"
    fa.write_text(">c1\n" + "ACGT" * 50 + "\n>c2\n" + "ACGT" * 50 + "\n")

    def rd(n, c):
        return f"{n}\t0\t{c}\t1\t60\t8M\t*\t0\t0\tACGTACGT\t" + "I" * 8 + "\n"

    sam = tmp_path / "s.sam"
    sam.write_text(
        "@HD\tVN:1.6\n@SQ\tSN:c1\tLN:200\n@SQ\tSN:c2\tLN:200\n"
        + rd("r1", "c1")
        + rd("r2", "c2")
        + rd("r3", "c1")
    )
    out = tmp_path / "s.so"
    r = _run("bam2so.py", "--infile", sam, "--fasta", fa, "--outfile", out)
    assert r.returncode != 0 and "not sorted" in r.stderr
    assert not out.exists() and not (tmp_path / "s.so.tmp").exists()


def test_bam2so_soft_masked_reference_and_hard_clip(tmp_path):
    pytest.importorskip("pysam")
    fa = tmp_path / "g.fa"
    fa.write_text(">c1\n" + ("acgt" * 10) + "\n")
    sam = tmp_path / "s.sam"
    sam.write_text(
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c1\tLN:40\n"
        + "".join(
            f"r{i}\t0\tc1\t1\t60\t{c}\t*\t0\t0\tACGTACGT\t" + "I" * 8 + "\n"
            for i, c in enumerate(["8M"] * 5 + ["4H8M"] * 5)
        )
    )
    out = tmp_path / "s.so"
    r = _run(
        "bam2so.py", "--infile", sam, "--fasta", fa, "--mc-snp", 2, "--outfile", out
    )
    assert r.returncode == 0, r.stderr
    assert [ln for ln in out.read_text().splitlines() if "\tsnp\t" in ln] == []


def test_so2plotable_name_clash_is_an_error(tmp_path):
    so = tmp_path / "in.so"
    so.write_text(
        "".join(
            str(SeqEntry(n, [1.0] * 5, [0.0] * 5, [], [])) + "\n"
            for n in ("TE:1", "TE/1")
        )
    )
    r = _run("so2plotable.py", "--so", so, "--outdir", tmp_path / "pl")
    assert r.returncode != 0 and "both map to" in r.stderr


def _smoke_so(path, alt_shift=0):
    """Two sequences with one SNP and one insertion each, deep enough to pass every filter."""
    ents = []
    for name in ("a_scg", "te1"):
        se = SeqEntry(
            name,
            np.full(400, 10.0),
            np.zeros(400),
            [SNP(name, 50, "A", 0, 4 + alt_shift, 0, 6 - alt_shift)],
            [Indel(name, "ins", 100, 2, 5 + alt_shift)],
        )
        ents.append(str(se) + "\n")
    Path(path).write_text("".join(ents))


def test_stats_and_compare_commands_run_end_to_end(tmp_path):
    outs = {}
    for sid, shift in (("s1", 0), ("s2", 2)):
        so = tmp_path / f"{sid}.so"
        _smoke_so(so, shift)
        for cmd, ext in (
            ("so2covstats.py", "covstats"),
            ("so2snpstats.py", "snpstats"),
            ("so2indelstats.py", "indelstats"),
        ):
            out = tmp_path / f"{sid}.{ext}.tsv"
            r = _run(cmd, "--so", so, "--sample-id", sid, "--outfile", out)
            assert r.returncode == 0, (cmd, r.stderr)
            assert len(out.read_text().splitlines()) >= 2, cmd  # header + data
            outs.setdefault(ext, []).append(out)
    for cmd, flag, ext in (
        ("compare_covstats.py", "--stats", "covstats"),
        ("compare_snpstats.py", "--snpstats", "snpstats"),
        ("compare_indelstats.py", "--indelstats", "indelstats"),
    ):
        out = tmp_path / f"cmp.{ext}.tsv"
        r = _run(cmd, flag, *outs[ext], "--outfile", out)
        assert r.returncode == 0, (cmd, r.stderr)
        assert len(out.read_text().splitlines()) >= 2, cmd


def test_estimate_command_and_argument_checks(tmp_path):
    so = tmp_path / "s.so"
    _smoke_so(so)
    r = _run("estimate-so.py", "--so", so, "--end-distance", 10)
    assert r.returncode == 0, r.stderr
    rows = [ln.split("\t") for ln in r.stdout.splitlines()]
    assert [x[0] for x in rows] == ["a_scg", "te1"] and rows[0][1] == "400"
    for bad in (["--exclude-quantile", "60"], ["--end-distance", "-1"]):
        r = _run("estimate-so.py", "--so", so, *bad)
        assert r.returncode == 2 and "Traceback" not in r.stderr, bad


def test_seqentryreader_only_skips_other_records(tmp_path):
    so = tmp_path / "s.so"
    _smoke_so(so)
    r = SeqEntryReader(str(so), only=lambda n: n.endswith("_scg"))
    assert [se.seqname for se in r] == ["a_scg"]
    r = SeqEntryReader(str(so), only=lambda n: n == "te1")  # unwanted record first
    assert [se.seqname for se in r] == ["te1"]


def test_normalize_arrays_stay_arrays_and_scale():
    se = SeqEntry("x", np.array([2.0, 4.0]), np.array([1.0, 0.0]), [], [])
    assert list(se.normalize(2.0).cov) == [1.0, 2.0]
    assert (
        "\t".join(str(se.normalize(2.0)).split("\n")[0].split("\t")[2:]) == "1.00 2.00"
    )


def test_gcmodel_tsv_weight_column_matches_applied_weight():
    m = GCModel(bin_width=0.5, min_expected=0.0, max_weight=5.0)
    m.observed = m.expected = np.array([1.0, 1.0])
    m.factor = np.array([0.1, 2.0])
    m.supported = np.array([True, True])
    rows = [r.split("\t") for r in m.to_tsv().splitlines()[1:]]
    assert [float(r[4]) for r in rows] == [m.weight(0.1), m.weight(0.9)] == [5.0, 0.5]


def test_plot_exits_nonzero_when_r_fails(tmp_path, monkeypatch):
    import subprocess

    import plot

    f = tmp_path / "a.plotable"
    f.write_text("x\n")
    monkeypatch.setattr(
        plot.subprocess,
        "run",
        lambda *a, **k: subprocess.CompletedProcess(a, 1, b"", b""),
    )
    with pytest.raises(SystemExit) as e:
        plot.single_file_mode(f, tmp_path / "out")
    assert e.value.code == 1
    with pytest.raises(SystemExit):
        plot.single_folder_mode(tmp_path, tmp_path / "out", threads=2)
    monkeypatch.setattr(
        plot.subprocess,
        "run",
        lambda *a, **k: subprocess.CompletedProcess(a, 0, b"", b""),
    )
    plot.single_file_mode(f, tmp_path / "out")  # success: no exit


def test_read_past_reference_end_does_not_crash_bam2so_or_plotable():
    # 20 bp reference; both reads run past its end (an aligner that does not clip them)
    b = SeqBuilder("A" * 20, "t", 5)
    for _ in range(5):
        b.add_read(15, "7M1I3M", 60, "A" * 11)  # insertion at 22, past the end
        b.add_read(
            15, "3M2D3M", 60, "A" * 6
        )  # deletion 18-20, ends at the reference end
    se = b.toSeqEntry(5, 0.1, 3, 0.01)
    assert [(i.type, i.pos, i.length) for i in se.indellist] == [("del", 18, 2)]
    rows = PlotableFormater.prepareForPrint(se, "x", load_bed(None), None)
    dels = [r for r in rows if r[2] == "del"]
    assert dels == [["t", "x", "del", "18", "21", "10.0", "5.0", "5"]]


def test_snpstats_frequency_ignores_gc_weights(tmp_path):
    # GC-corrected .so: 8 reads weigh 5 in coverage, but SNP counts stay unweighted (4 A, 4 T)
    from so2snpstats import compute_snpstats

    se = SeqEntry(
        "te", np.full(20, 5.0), np.zeros(20), [SNP("te", 10, "A", 4, 4, 0, 0)], []
    )
    so, out = tmp_path / "s.so", tmp_path / "s.tsv"
    so.write_text(str(se) + "\n")
    compute_snpstats(so, "s", out)
    head, row = [r.split("\t") for r in out.read_text().splitlines()]
    got = dict(zip(head, row))
    assert (got["A_freq"], got["T_freq"], got["major_alt"], got["major_alt_freq"]) == (
        "0.5",
        "0.5",
        "T",
        "0.5",
    )


def test_indelstats_frequency_ignores_gc_weights_and_survives_normalize(tmp_path):
    from so2indelstats import compute_indelstats

    b = SeqBuilder("A" * 20, "te", 5)
    for _ in range(10):  # every read carries the insertion, each weighs 0.5
        b.add_read(0, "5M2I5M", 60, "A" * 12, weight=0.5)
    so, out = tmp_path / "s.so", tmp_path / "s.tsv"
    so.write_text(str(b.toSeqEntry(5, 0.1, 3, 0.01).normalize(2.0)) + "\n")
    compute_indelstats(so, "s", out)
    head, row = [r.split("\t") for r in out.read_text().splitlines()]
    assert dict(zip(head, row))["indel_freq"] == "1.0"


def test_indel_line_without_frequency_still_parses():
    # .so files from before the frequency column
    i = Indel.parse(["te", "ins", "5", "2", "3.00"])
    assert (i.pos, i.length, i.count, i.freq) == (5, 2, 3.0, None)


def test_bam2so_skips_empty_fasta_record_so_output_stays_readable(tmp_path):
    pytest.importorskip("pysam")
    fa = tmp_path / "g.fa"
    fa.write_text(">empty\n>c1\n" + "ACGT" * 10 + "\n")
    sam = tmp_path / "s.sam"
    sam.write_text(
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c1\tLN:40\n"
        + f"r1\t0\tc1\t1\t60\t8M\t*\t0\t0\tACGTACGT\t{'I' * 8}\n"
    )
    out = tmp_path / "s.so"
    r = _run("bam2so.py", "--infile", sam, "--fasta", fa, "--outfile", out)
    assert r.returncode == 0, r.stderr
    assert "empty" in r.stderr  # warned by name
    assert [se.seqname for se in SeqEntryReader(str(out))] == ["c1"]


@pytest.mark.parametrize(
    "stats,compare,flag",
    [
        ("so2snpstats.py", "compare_snpstats.py", "--snpstats"),
        ("so2indelstats.py", "compare_indelstats.py", "--indelstats"),
    ],
)
def test_compare_refuses_two_files_with_the_same_sample_id(
    tmp_path, stats, compare, flag
):
    outs = []
    for i, shift in enumerate((0, 2)):
        so, out = tmp_path / f"{i}.so", tmp_path / f"{i}.tsv"
        _smoke_so(so, shift)
        assert (
            _run(stats, "--so", so, "--sample-id", "s", "--outfile", out).returncode
            == 0
        )
        outs.append(out)
    res = tmp_path / "cmp.tsv"
    r = _run(compare, flag, *outs, "--outfile", res)
    assert r.returncode == 1 and "sample" in r.stderr.lower()
    assert not res.exists()


def test_compare_snps_flags_gain_flip_and_freq_shift():
    import pandas as pd

    from compare_snpstats import compare_snps

    def row(s, pos, alt, f):
        base = {
            "A": 0,
            "T": 0,
            "C": 0,
            "G": 0,
            "A_freq": 0,
            "T_freq": 0,
            "C_freq": 0,
            "G_freq": 0,
        }
        return {
            "seqid": "te",
            "pos": pos,
            "sampleid": s,
            "cov": 10,
            "refc": "A",
            **base,
            "major_alt": alt,
            "major_alt_freq": f,
        }

    long = pd.DataFrame(
        [
            row("s1", 1, "T", 0.5),
            row("s2", 1, "T", 0.5),  # same in both: no flag
            row("s1", 2, "T", 0.5),
            row("s2", 2, "G", 0.5),  # other major allele: flip
            row("s1", 3, "T", 0.9),  # only in s1: gain, 0.9 - 0 shift
            row("s1", 4, "T", 0.1),
            row("s2", 4, "T", 0.95),  # 0.85 swing
        ]
    )
    got = compare_snps(long, ["s1", "s2"], 0.8).set_index("pos")["flag"].to_dict()
    assert got == {
        1: "",
        2: "SNP_FLIP",
        3: "SNP_GAIN|SNP_FREQ_SHIFT",
        4: "SNP_FREQ_SHIFT",
    }


def test_compare_indels_flags_gain_and_freq_shift_per_length():
    import pandas as pd

    from compare_indelstats import compare_indels

    def row(s, length, f):
        return {
            "seqid": "te",
            "pos": 10,
            "sampleid": s,
            "type": "ins",
            "cov": 10,
            "indel_length": length,
            "indel_count": 5,
            "indel_freq": f,
        }

    long = pd.DataFrame(
        [
            row("s1", 2, 0.5),
            row("s2", 2, 0.4),  # same event, small shift: no flag
            row("s1", 3, 0.9),  # other length at the same position, s1 only
        ]
    )
    got = (
        compare_indels(long, ["s1", "s2"], 0.8)
        .set_index("indel_length")["flag"]
        .to_dict()
    )
    assert got == {2: "", 3: "INDEL_GAIN|INDEL_FREQ_SHIFT"}


@pytest.mark.parametrize(
    "cmd", ["so2snpstats.py", "so2indelstats.py", "so2covstats.py"]
)
def test_stats_command_that_fails_midway_leaves_no_output(tmp_path, cmd):
    so, out = tmp_path / "s.so", tmp_path / "s.tsv"
    _smoke_so(so)
    with open(so, "a") as f:
        f.write("broken\tcov\t1 2 3\n")  # no ambcov line: parsing this record fails
    r = _run(cmd, "--so", so, "--sample-id", "s", "--outfile", out)
    assert r.returncode != 0
    assert not out.exists() and not Path(f"{out}.tmp").exists()


@pytest.mark.parametrize(
    "cmd",
    [
        "bam2so",
        "gcmodel",
        "normalize",
        "estimate",
        "so2plotable",
        "plot",
        "covstats",
        "covcompare",
        "snpstats",
        "snpcompare",
        "indelstats",
        "indelcompare",
    ],
)
def test_every_subcommand_has_version_and_log_level(cmd):
    from version import __version__

    r = _run("reveal.py", cmd, "--version")
    assert r.returncode == 0 and __version__ in r.stdout, (cmd, r.stderr)
    assert "--log-level" in _run("reveal.py", cmd, "--help").stdout, cmd
