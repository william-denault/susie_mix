"""Check the released casebook, annotation boundaries and comparison conventions.

Run from the susie_mix root with the revision's visual folder as the argument.
"""
from collections import defaultdict
import csv
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from pypdf import PdfReader

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"functions"))
from gtex_model_table import HEADERS, dnase_hits, gap_to_additive


def test_coordinates():
    ids=["chr1_"+str(i)+"_A_G_b38_A" for i in (10,11,12,13)]
    with TemporaryDirectory() as folder:
        bed=Path(folder)/"test.bed"
        bed.write_text("chr1\t10\t12\n",encoding="utf8")
        assert list(dnase_hits(ids,bed).values())==[False,True,True,False]
    refs=[dict(cs=c,lead_snp=s,retained=keep) for c,s,keep in
          [("L1",ids[0],"True"),("L2",ids[2],"True"),("L3",ids[3],"False")]]
    z={"lead_snp":ids[-1],"matched":"FALSE"}
    assert gap_to_additive(z,refs)=="L2  1"
    assert gap_to_additive(z,refs[2:])=="L3  0"
    assert gap_to_additive(z,[])=="—"
    z.update(matched="TRUE",add_cs="L1",overlap_hp="L1")
    assert gap_to_additive(z,refs)=="L1  3"


def check_book(visual):
    rows=defaultdict(list)
    with (visual/"shared_snp_profiles.csv").open(encoding="utf-8-sig",newline="") as f:
        for r in csv.DictReader(f):
            rows[r["gene"]].append(r)
    assert len(rows)==7 and sum(map(len,rows.values()))==124
    for records in rows.values():
        magnitudes=[abs(float(r["delta_mean"])) for r in records]
        assert magnitudes==sorted(magnitudes,reverse=True)
        assert all(r["npmle_2dell"] and r["unimodal_2dell"] for r in records)
    assert sum(r["in_panel_A"]=="True" for rs in rows.values() for r in rs)==24
    book=PdfReader("html_reports/cases/shortlisted_cases.pdf")
    assert len(book.pages)==46
    regions=0
    seen=set()
    for p in book.pages:
        body=" ".join(p.extract_text().split())
        assert "2ΔELL" in body
        if "Model and CS" in body:
            regions+=1
            assert all(k in body for k in HEADERS),body[:500]
            assert "2ΔELL unavailable" not in body
            if "KANK3" in body:
                assert all(v in body for v in ("+25.98","+26.06","23.78","22,001","0.0434","0.3210"))
            if "YBEY" in body:
                assert "20,659" in body and "+13.04" in body and "+12.93" in body
            if "PIGZ" in body:
                assert "6.08" in body and "13.87" in body and "L1 37" in body
        elif "Across tissues" in body:
            gene,=[g for g in rows if g+" / Across tissues" in body]
            selected=[r for r in rows[gene] if r["in_panel_A"]=="True"]
            where=[body.index(r["tissue"],body.index("Normalized expression by genotype")) for r in selected]
            assert where==sorted(where)
            seen.add(gene)
    assert regions==38 and seen==set(rows)
    print(f"Verified {regions} regional tables, 7 ordered cross-tissue panels, the TSKS comparison and 124 fit-score pairs.")


if __name__=="__main__":
    test_coordinates()
    check_book(Path(sys.argv[1]))
