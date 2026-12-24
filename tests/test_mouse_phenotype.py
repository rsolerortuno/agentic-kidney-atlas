"""B13-M68: mouse kidney phenotype (synthetic MGI tables; no raw file)."""
import gzip

import pandas as pd

from ccrcc import mouse_phenotype as mp

CFG = {"inputs_dir": ".", "kidney_term_regex": r"kidney|\brenal\b|nephr|glomerul|podocyte", "exclude_term_regex": "adrenal",
       "neoplasia_term_regex": r"neoplas|tumou?r|carcinom|cancer|adenoma", "controls": ["VHL"], "top_terms": 3}
VOCAB = {"MP:1": "kidney cyst", "MP:2": "abnormal adrenal gland morphology", "MP:3": "thymus cyst", "MP:4": "increased kidney tumor incidence",
         "MP:5": "abnormal glomerular filtration rate", "MP:6": "increased renal carcinoma incidence", "MP:7": "tubulointerstitial nephritis",
         "MP:8": "abnormal renal tubule morphology"}


def test_term_sets_are_chosen_by_name_and_exclude_adrenal_and_other_cysts():
    kidney, neo = mp.term_sets(pd.Series(VOCAB), CFG)
    assert kidney == {"MP:1", "MP:4", "MP:5", "MP:6", "MP:7", "MP:8"}     # glomerular is a kidney term; the adrenal term and the thymus cyst are not
    assert "MP:2" not in kidney and "MP:3" not in kidney
    assert neo == {"MP:4", "MP:6"}


def test_single_gene_genotypes_keep_conditional_knockouts_and_drop_double_mutants():
    human = pd.Series({"MGI:1": "VHL", "MGI:2": "PKD1"})
    g = pd.DataFrame({"genotype": ["g1", "g2", "g3", "g4"], "markers": ["MGI:1|MGI:99", "MGI:1|MGI:2", "MGI:99", None], "mp": ["MP:1"] * 4})
    out = mp.single_gene_genotypes(g, human)
    assert list(out["genotype"]) == ["g1"] and list(out["gene"]) == ["VHL"]  # Cre-like marker without ortholog ignored; double mutant out; no marker out


def _write(tmp, name, text):
    (tmp / name).write_bytes(gzip.compress(text.encode()))


def test_run_end_to_end_on_synthetic_mgi_and_the_control(tmp_path, monkeypatch):
    _write(tmp_path, "mgi_voc_mp.rpt", "\n".join(f"{k}\t{v}\tdef" for k, v in VOCAB.items()) + "\n")
    _write(tmp_path, "mgi_hmd_human.rpt", "VHL\t1\tVhl\tMGI:10\nPKD1\t2\tPkd1\tMGI:11\nGAPDH\t3\tGapdh\tMGI:12\n")
    rows = ["g1\ta1\tbg\tMP:1\t111|222\tMGI:10\tx", "g2\ta2\tbg\tMP:4\t333\tMGI:10\tx", "g3\ta3\tbg\tMP:1\t444\tMGI:11\tx", "g4\ta4\tbg\tMP:2\t555\tMGI:12\tx"]
    _write(tmp_path, "mgi_phenogenomp.rpt", "\n".join(rows) + "\n")
    monkeypatch.setattr(mp, "RAW", tmp_path)
    s = mp.run(write=False, c=CFG)
    assert s["genes_with_a_kidney_phenotype"] == 2 and s["genes_with_a_human_ortholog"] == 3          # GAPDH only has an adrenal term
    assert s["genes_with_kidney_neoplasia_phenotype"] == 1
    vhl = s["positive_control"]["genes"]["VHL"]
    assert vhl["has_a_kidney_phenotype"] and vhl["kidney_genotypes"] == 2 and vhl["kidney_neoplasia_genotypes"] == 1 and s["positive_control"]["met"]
    s2 = mp.run(write=False, c={**CFG, "controls": ["GAPDH"]})
    assert s2["positive_control"]["met"] is False                                                     # a control without a kidney phenotype fails


def test_mcp_tool_does_not_hand_out_an_uncitable_record(tmp_path, monkeypatch):
    from ccrcc.mcp_servers import external as ext
    pd.DataFrame({"gene": ["VHL"], "kidney_genotypes": [2], "kidney_neoplasia_genotypes": [1], "top_terms": ["kidney cyst (2)"]}).to_parquet(tmp_path / "mouse_kidney.parquet")
    monkeypatch.setattr(ext, "PROCESSED", tmp_path)
    monkeypatch.setattr(ext, "canonical_gene", lambda g: g)
    monkeypatch.setattr(ext, "existing", lambda e: None)                                             # the record is not in the (frozen) graph
    r = ext.mouse_phenotype("VHL")
    assert r["kidney_genotypes"] == 2 and r.get("evidence_id") is None and r["citable"] is False
    assert "no kidney phenotype" in ext.mouse_phenotype("TP53")["message"]
