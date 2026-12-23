"""Offline checks for the Git companion, new decomposition, and citation order."""
import unittest, re, json, tempfile
from pathlib import Path
import numpy as np
from decomposition import decompose,grouped_predictions
from source_contract import read_archive,SOURCE_SHA256
from analysis import auc
from compare_results import compare

ROOT=Path(__file__).resolve().parents[1];RESULTS=ROOT/"reviewer_code/results"

class RepositoryChecks(unittest.TestCase):
    def test_bibliography(self):
        s=(ROOT/"paper/maths_methods.tex").read_text()
        bib=(ROOT/"paper/references.tex").read_text()
        ordered=list(dict.fromkeys(k.strip() for group in re.findall(r"\\cite\{([^}]+)\}",s) for k in group.split(",")))
        entries=re.findall(r"\\bibitem\{([^}]+)\}",bib)
        self.assertEqual(ordered,entries)
        self.assertEqual(len(entries),55)
        self.assertEqual(len(entries),len(set(entries)))
    def test_fitted_decomposition(self):
        r=json.loads((RESULTS/"fitted_decomposition.json").read_text())
        point=json.loads((RESULTS/"actual_model_audit.json").read_text())
        fixed=json.loads((RESULTS/"actual_cohort_audit.json").read_text())
        self.assertEqual(r["source_sha256"],SOURCE_SHA256)
        for gene,z in r["cohorts"].items():
            for v in z.values():
                T,W=v["T"],v["W"]
                self.assertAlmostEqual(v["pooled"],(W*v["within_pair"]+(T-W)*v["between"])/T,places=12)
            self.assertAlmostEqual(z["fixed_alpha_missense"]["pooled"],fixed[gene]["point"]["pooled"],places=12)
            self.assertAlmostEqual(z["grouped_four_feature"]["pooled"],point[gene]["observed"]["grouped_cv"],places=12)
            self.assertAlmostEqual(z["apparent_four_feature"]["pooled"],point[gene]["observed"]["apparent"],places=12)
            self.assertEqual(z["residue_constant_reference"]["within_pair"],.5)
            self.assertEqual(z["grouped_four_feature"]["mixed_residues"],z["grouped_four_feature"]["varying_mixed_residues"])
    def test_cluster_constant_and_ties(self):
        y=np.array([1,0,1,0,0,1]);g=np.repeat(np.arange(3),2)
        for s in [g,np.zeros(6)]:
            d=decompose(y,s,g)
            self.assertEqual(d["within_equal"],.5)
            self.assertEqual(d["within_pair"],.5)
            self.assertEqual(d["varying_mixed_residues"],0)
            self.assertAlmostEqual(d["pooled"],auc(y,s))
        a=decompose(y,np.arange(6),g)
        self.assertAlmostEqual(a["pooled"],(a["W"]*a["within_pair"]+(a["T"]-a["W"])*a["between"])/a["T"])
    def test_no_mixed_residues(self):
        d=decompose([0,0,1,1],[1,2,3,4],[0,0,1,1])
        self.assertIsNone(d["within_equal"]);self.assertIsNone(d["within_pair"])
        self.assertEqual(d["between"],1)
    def test_grouped_pipeline_smoke(self):
        rng=np.random.default_rng(123)
        g=np.repeat(np.arange(30),2);y=np.tile([0,1],30)
        X=rng.normal(size=(len(y),4))
        o=grouped_predictions(X,y,g)
        self.assertTrue(np.isfinite(o).all())
        self.assertTrue(((o>=0)&(o<=1)).all())
        self.assertEqual(decompose(y,o,g)["mixed_residues"],30)
    def test_archive_mismatch_fails(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)/"other.csv";p.write_text("label\n1\n")
            with self.assertRaisesRegex(ValueError,"SHA-256 mismatch"):
                read_archive(p)
    def test_compare(self):
        compare({"x":[1,.1]},{"x":[1,.100000001]})
        with self.assertRaises(AssertionError):compare({"x":1},{"x":2})
    def test_required_results(self):
        for name in ["actual_cohort_audit","actual_model_audit","fitted_decomposition","extensions","extended_designs","extended_coverage","cohorts","coverage","cv","lda","leakage"]:
            self.assertIsNotNone(json.loads((RESULTS/(name+".json")).read_text()))
if __name__=="__main__":unittest.main(verbosity=2)
