"""Small deterministic tests, run with python -m unittest -v."""
import csv
import tempfile
import unittest
from pathlib import Path

import numpy as np
import prepare as prep
import evaluate as ev
import quadratic
from controls import simulate


class DataTest(unittest.TestCase):
    def test_cut_before_interpolation(self):
        t = np.arange(0,7,.07)
        r = np.ones_like(t)
        original = prep.bin_prefix(t,r)
        np.testing.assert_allclose(original,.5)
        r[t>5] = 1e24
        np.testing.assert_array_equal(original,prep.bin_prefix(t,r))
        self.assertIsNone(prep.bin_prefix(t[:50],r[:50]))
        self.assertIsNone(prep.bin_prefix(t,0*r))

    def test_mutual_uniqueness_and_dateline(self):
        sc=[(0,0,179.9),(100,0,1)]
        gc=[(5,0,-179.9),(90,0,1),(110,0,1)]
        self.assertEqual(prep.pair(sc,gc),[0,"ambiguous"])
        self.assertEqual(prep.pair(sc+[(10,0,179.9)],gc)[0],"ambiguous")
        self.assertEqual(prep.pair([(0,0,150)],gc),["unmatched"])

    def test_catalog_fixture(self):
        with tempfile.TemporaryDirectory() as root:
            p = Path(root)
            # Fabricated five-line entry. Only reference hypocenter, event ID and moment are read.
            (p/"test.ndk").write_text(
                "PDEW 2016/06/22 03:54:40.6 -30.64  -71.69  26.0 0.0 5.1 SYNTHETIC\n"
                "C201606220354Z   B:  0    0    0\nCENTROID: example\n26  0.1\n"
                "V10   4.325 72 309  -0.097  1 217  -4.218 18 127   4.271 216 27   89  37 63   91\n")
            uid = "20160622_035440_Test"
            folder = p/("FCTs_"+uid)
            folder.mkdir()
            for pre in ("fctmoysource_", "fctoptsource_"):
                (folder/(pre+uid)).write_text("2016 06 22 03 54 40.0 -30.64 -71.69\n26 1e21 8.0 35 40 50 32 30 12\n"
                                             +"".join(f"{i/10:.1f} 1e16\n" for i in range(80)))
            meta = prep.build(p,p/"test.ndk",p/"out")
            self.assertEqual(meta["counts"],{"included":1})
            data = ev.load(p/"out/events.npz")
            self.assertAlmostEqual(data["y"][0],(np.log10(4.271)+26-16.1)*2/3)
            self.assertAlmostEqual(data["lon"][0],-71.69)
            np.testing.assert_allclose(data["q"],5e15)


class Checks(unittest.TestCase):
    def setUp(self):
        t = tempfile.TemporaryDirectory()
        self.addCleanup(t.cleanup)
        self.file = Path(t.name)/"pred.csv"
        np.savez(self.file.with_suffix(".npz"),**simulate("planted",450))
        self.d = ev.load(self.file.with_suffix(".npz"))
        self.a,self.p = ev.replay(self.d, ev.knn)

    def test_does_not_train_on_test_labels(self):
        self.d["y"][self.d["year"]>=2019] += 1
        self.assertEqual(ev.replay(self.d,ev.knn),(self.a,self.p))

    def test_quadratic_holdout_and_reference(self):
        anchor, predictions = ev.replay(self.d, quadratic.fit_predict)
        self.assertEqual(anchor, self.a)
        self.d["y"][self.d["year"] >= 2019] *= 2
        self.assertEqual(ev.replay(self.d, quadratic.fit_predict), (anchor, predictions))
        ev.write_predictions(self.file,predictions)
        self.assertEqual(ev.read_predictions(self.file, anchor), predictions)

    def test_pinned_csv_rejects_unknown_inputs(self):
        self.file.write_text("event_id,origin_time\n")
        with self.assertRaisesRegex(ValueError, "unmodified GCMT CSV"):
            prep.read_pilot_csv(self.file)

    def test_invalid_submissions(self):
        ev.write_predictions(self.file,self.p)
        self.assertEqual(ev.read_predictions(self.file,self.a),self.p)
        with self.file.open() as f:
            body = list(csv.reader(f))
        for broken in (body[:-1],body+[body[1]],body[:1]+[["FAKE"]+body[1][1:]]+body[2:],
                       body[:1]+[body[1][:-1]+["nan"]]+body[2:],
                       body[:1]+[body[1][:3]+["9.1","9.1"]]+body[2:]):
            with self.file.open("w",newline="") as f:
                csv.writer(f).writerows(broken)
            with self.assertRaises(ValueError):
                ev.read_predictions(self.file,self.a)

    def test_equal_predictions(self):
        same = {k:(v,v) for k,v in self.a.items()}
        rep = ev.score(self.d,self.a,same)
        self.assertEqual(rep["worst_band"],[0.,0.])
        self.assertFalse(rep["all_lower_endpoints_positive"])

    def test_late_bins_and_state(self):
        q = self.d["q"][:,1]
        modified = q.copy()
        modified[:,:4] = modified[:,3::-1]
        self.assertFalse(np.allclose(ev.features(q,"full")[1],ev.features(modified,"full")[1]))
        np.testing.assert_allclose(ev.features(q,"late")[1],ev.features(modified,"late")[1])

    def test_artifact_and_null_have_same_states(self):
        x = simulate("null",600)
        y = simulate("artifact",600)
        np.testing.assert_array_equal(x["y"],y["y"])
        for j in range(2):
            sx,hx = ev.features(x["q"][:,j],"full")
            sy,hy = ev.features(y["q"][:,j],"full")
            np.testing.assert_allclose(sx,sy)
            self.assertFalse(np.allclose(hx,hy))


if __name__ == "__main__":
    unittest.main()
