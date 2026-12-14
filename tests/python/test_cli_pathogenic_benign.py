"""End-to-end ``annotsv`` run on an annotations directory laid out like the
installed Human bundle (``make install-human-annotation``):

* ``Annotations_Human/FtIncludedInSV/PathogenicSV/<build>/pathogenic_<type>_SV_<build>.sorted.bed``
* ``Annotations_Human/FtIncludedInSV/PathogenicSNVindel/<build>/pathogenic_SNVindel_<build>.sorted.bed``
* ``Annotations_Human/SVincludedInFt/BenignSV/<build>/benign_<type>_SV_<build>.sorted.bed``
  and ``overlappedGenes_<tx>_in_benign_<type>_SV_<build>.tsv``

The bundle ships the sorted BEDs ready to use (no ClinVar/dbVar download to
format). The command line must write the P_*, po_P_*, P_snvindel_*, B_* and
po_B_* columns of the configfile, filled, and keep the UTF-8 text of the
sources (ClinVar phenotypes) as UTF-8 whatever the locale.
"""
import gzip
import os
import shutil

import pytest

from annotsv import cli

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
pytestmark = pytest.mark.skipif(shutil.which("bedtools") is None, reason="bedtools not installed")

BUILDS = ("GRCh37", "GRCh38", "CHM13")
TYPES = ("Gain", "Loss", "Ins", "Inv")


def _tx(name, chrom, strand, gene, start, end):
    """One ncbiRefSeq.txt row with two exons."""
    mid = (start + end) // 2
    return "\t".join(["0", name, chrom, strand, str(start), str(end), str(start + 10), str(end - 10), "2",
                      f"{start},{mid + 100},", f"{mid},{end},", "0", gene, "cmpl", "cmpl", "0,0,"])


def _write(path, lines):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("".join(line + "\n" for line in lines), encoding="utf-8")


def _bundle(root):
    base = root / "ann" / "Annotations_Human"
    genes = base / "Genes" / "GRCh38"
    genes.mkdir(parents=True)
    rows = [_tx("NM_000001.1", "chr1", "+", "GENEA", 120000, 150000),
            _tx("NM_000002.1", "chr1", "-", "GENEB", 510000, 520000),
            _tx("NM_000003.1", "chr1", "+", "GENEC", 900000, 905000)]
    with gzip.GzipFile(genes / "ncbiRefSeq.txt.gz", "wb", mtime=0) as f:
        f.write(("\n".join(rows) + "\n").encode())
    _write(base / "Gene-based" / "NCBIandHGNCgeneID" / "results.txt",
           ["HGNC ID\tApproved symbol\tPrevious symbols\tAlias symbols\tNCBI Gene ID"]
           + [f"HGNC:{i}\t{g}\t\t\t{1000 + i}" for i, g in enumerate(("GENEA", "GENEB", "GENEC"))])

    # Pathogenic SV: <chrom> <start> <end> <phen> <hpo> <source> <coord> (BED coordinates,
    # written start+1 in the output)
    patho = {
        "Loss": ["1\t110000\t130000\tSjögren syndrome\tHP:0000100 HP:0000200\tCLN:111\t1:110000-130000",
                 "1\t190000\t260000\tPartial loss disorder\t\tdbVar:nssv1\t1:190000-260000"],
        "Gain": ["1\t515000\t525000\tDup disorder\t\tClinGen:ISCA-1\t1:515000-525000",
                 "1\t580000\t700000\tPartial gain disorder\t\tdbVar:nssv2\t1:580000-700000"],
        "Ins": ["1\t901000\t901001\tIns disorder\t\tCLN:222\t1:901000-901001"],
    }
    # No pathogenic Inv file in the bundle: Tcl then drops the P_inv_* columns
    for build in BUILDS:
        d = base / "FtIncludedInSV" / "PathogenicSV" / build
        for t in ("Gain", "Loss", "Ins"):
            _write(d / f"pathogenic_{t}_SV_{build}.sorted.bed", patho[t] if build == "GRCh38" else [])
    _write(base / "FtIncludedInSV" / "PathogenicSNVindel" / "GRCh38" / "pathogenic_SNVindel_GRCh38.sorted.bed",
           ["1\t125000\t125001\tCafé-au-lait spots|Other\t\tCLN:333\t1:125000-125001"])

    # Benign SV: <chrom> <start> <end> <source> <coord> <AFmax>
    benign = {
        "Loss": ["1\t50000\t250000\tgnomAD:DEL_1\t1:50000-250000\t0.05",
                 "1\t60000\t240000\tDGV:rare\t1:60000-240000\t0.001"],
        "Gain": ["1\t400000\t700000\tgnomAD:DUP_1\t1:400000-700000\t0.2",
                 "1\t505000\t512000\tDGV:dup2\t1:505000-512000\t0.3"],
        "Ins": [], "Inv": [],
    }
    overlapped = {"Loss": ["1:50000-250000\tGENEA"], "Gain": ["1:400000-700000\tGENEB", "1:505000-512000\tGENEB"],
                  "Ins": [], "Inv": []}
    for build in BUILDS:
        d = base / "SVincludedInFt" / "BenignSV" / build
        for t in TYPES:
            _write(d / f"benign_{t}_SV_{build}.sorted.bed", benign[t] if build == "GRCh38" else [])
            if build == "GRCh38":
                for tx in ("RefSeq", "ENSEMBL"):
                    _write(d / f"overlappedGenes_{tx}_in_benign_{t}_SV_{build}.tsv", overlapped[t])
    return str(root / "ann")


@pytest.fixture
def real_install(tmp_path):
    etc = tmp_path / "install" / "etc" / "AnnotSV"
    etc.mkdir(parents=True)
    shutil.copy(os.path.join(ROOT, "etc", "AnnotSV", "configfile"), etc / "configfile")
    return str(tmp_path / "install")


def _run(tmp_path, install_dir, out_name):
    ann = _bundle(tmp_path)
    sv = tmp_path / "input" / "sv.bed"
    _write(sv, ["#chrom\tstart\tend\tSV_type",
                "chr1\t100000\t200000\tDEL",
                "chr1\t500000\t600000\tDUP",
                "chr1\t900000\t902000\tINS"])
    out = tmp_path / "out"
    rc = cli.main(["-SVinputFile", str(sv), "-annotationsDir", ann, "-outputDir", str(out),
                   "-outputFile", out_name, "-genomeBuild", "GRCh38", "-SVinputInfo", "1", "-svtBEDcol", "4"],
                  install_dir=install_dir, check_tools=False)
    assert rc == 0
    with open(out / out_name, "rb") as f:
        data = f.read()
    lines = data.decode("utf-8").rstrip("\n").split("\n")   # strict: the output is UTF-8
    header = lines[0].split("\t")
    rows = {}
    for line in lines[1:]:
        ls = line.split("\t")
        rows[(ls[header.index("SV_start")], ls[header.index("Annotation_mode")], ls[header.index("Gene_name")])] = \
            dict(zip(header, ls))
    return header, rows


# The 44 columns of a Tcl AnnotSV run on the installed bundle (default configfile)
EXPECTED_COLS = """P_gain_phen P_gain_hpo P_gain_source P_gain_coord P_loss_phen P_loss_hpo P_loss_source
P_loss_coord P_ins_phen P_ins_hpo P_ins_source P_ins_coord po_P_gain_phen po_P_gain_hpo po_P_gain_source
po_P_gain_coord po_P_gain_percent po_P_loss_phen po_P_loss_hpo po_P_loss_source po_P_loss_coord
po_P_loss_percent P_snvindel_nb P_snvindel_phen B_gain_source B_gain_coord B_gain_AFmax B_loss_source
B_loss_coord B_loss_AFmax B_ins_source B_ins_coord B_ins_AFmax B_inv_source B_inv_coord B_inv_AFmax
po_B_gain_allG_source po_B_gain_allG_coord po_B_gain_someG_source po_B_gain_someG_coord po_B_loss_allG_source
po_B_loss_allG_coord po_B_loss_someG_source po_B_loss_someG_coord""".split()


def test_pathogenic_and_benign_columns_with_installed_layout(tmp_path, real_install):
    header, rows = _run(tmp_path, real_install, "X.annotsv.tsv")

    # The configfile columns, in the Tcl order, right after RE_gene
    i = header.index("RE_gene") + 1
    assert header[i:i + len(EXPECTED_COLS)] == EXPECTED_COLS

    loss = rows[("100001", "full", "GENEA")]
    assert loss["P_loss_phen"] == "Sjögren syndrome"
    assert loss["P_loss_hpo"] == "HP:0000100;HP:0000200"
    assert loss["P_loss_source"] == "CLN:111"
    assert loss["P_loss_coord"] == "1:110001-130000"
    assert loss["po_P_loss_source"] == "dbVar:nssv1"
    assert loss["po_P_loss_coord"] == "1:190001-260000"
    assert loss["P_snvindel_nb"] == "1"
    assert loss["P_snvindel_phen"] == "Café-au-lait spots;Other"
    # benignAF 0.01: the DGV:rare SV (AF 0.001) is not kept
    assert loss["B_loss_source"] == "gnomAD:DEL_1"
    assert loss["B_loss_coord"] == "1:50001-250000"
    assert loss["B_loss_AFmax"] == "0.05"
    assert loss["P_gain_coord"] == "" and loss["B_gain_coord"] == ""

    gain = rows[("500001", "full", "GENEB")]
    assert gain["P_gain_source"] == "ClinGen:ISCA-1"
    assert gain["po_P_gain_source"] == "dbVar:nssv2"
    assert gain["B_gain_source"] == "gnomAD:DUP_1"
    assert gain["B_gain_AFmax"] == "0.2"
    assert gain["po_B_gain_allG_coord"] == "1:400001-700000;1:505001-512000"
    assert gain["P_loss_coord"] == ""


def test_utf8_output_whatever_the_locale(tmp_path, real_install, monkeypatch):
    """A Latin-1 or ASCII locale must not change the output bytes (Tcl writes them as read)."""
    real_open = open

    def latin1_default_open(file, mode="r", *args, **kwargs):
        if "b" not in mode and "encoding" not in kwargs and len(args) < 2:
            kwargs["encoding"] = "latin-1"
        return real_open(file, mode, *args, **kwargs)

    monkeypatch.setattr("builtins.open", latin1_default_open)
    header, rows = _run(tmp_path, real_install, "X.annotsv.tsv")
    assert rows[("100001", "full", "GENEA")]["P_loss_phen"] == "Sjögren syndrome"
