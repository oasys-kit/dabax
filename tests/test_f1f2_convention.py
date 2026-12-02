"""
Tests of the f1 convention of the f1f2 files: Fi(Z, E) must return the anomalous correction f' (not the total
f1 = Z + f'), also for files derived from a DABAX table, such as f1f2_WindtWithCompton.dat (f2 of f1f2_Windt.dat
multiplied by (mu_photo + mu_Compton)/mu_photo, f1 unchanged). Run from the repository root with:
    python -m unittest tests.test_f1f2_convention -v
The tests that read DABAX files are skipped if the DABAX repository cannot be reached.
"""
import unittest

import dabax.dabax_base as dabax_base
from dabax.dabax_base import DabaxBase
from dabax.dabax_files import dabax_f1f2_base_file, dabax_f1f2_total

DABAX_REPOSITORY = DabaxBase().get_dabax_repository()


def _network_available():
    try:
        dabax_base._OPENER.open(DABAX_REPOSITORY + "f1f2_WindtWithCompton.dat", timeout=10).close()
        return True
    except Exception:
        return False


NETWORK = _network_available()
needs_network = unittest.skipUnless(NETWORK, "DABAX repository %s not reachable" % DABAX_REPOSITORY)


class TestBaseFile(unittest.TestCase):

    def test_base_file(self):
        self.assertEqual(dabax_f1f2_base_file("f1f2_Windt.dat"), "f1f2_Windt.dat")
        self.assertEqual(dabax_f1f2_base_file("f1f2_WindtWithCompton.dat"), "f1f2_Windt.dat")
        self.assertEqual(dabax_f1f2_base_file("f1f2_asf_Kissel.dat"), "f1f2_asf_Kissel.dat")
        self.assertIsNone(dabax_f1f2_base_file("my_f1f2.dat"))

    def test_total(self):
        for f in ("f1f2_Windt.dat", "f1f2_WindtWithCompton.dat", "f1f2_Henke.dat", "f1f2_EPDL97.dat",
                  "f1f2_Chantler.dat", "f1f2_asf_Kissel.dat"):
            self.assertTrue(dabax_f1f2_total(f), f)
        for f in ("f1f2_Sasaki.dat", "f1f2_CromerLiberman.dat", "f1f2_BrennanCowan.dat", "my_f1f2.dat"):
            self.assertFalse(dabax_f1f2_total(f), f)


@needs_network
class TestFprime(unittest.TestCase):

    def test_windt_with_compton(self):
        from dabax.dabax_xraylib import DabaxXraylib
        plain = DabaxXraylib(file_f1f2="f1f2_Windt.dat")
        comp = DabaxXraylib(file_f1f2="f1f2_WindtWithCompton.dat")
        for E in (20.0, 70.0):
            self.assertLess(abs(comp.Fi(14, E)), 0.1)                        # f'(Si) ~ 0, not ~ Z = 14
            self.assertAlmostEqual(comp.Fi(14, E), plain.Fi(14, E), places=6)  # f1 unchanged
        self.assertGreater(comp.Fii(14, 70.0) / plain.Fii(14, 70.0), 2.5)   # Compton factor ~2.9 at 70 keV


if __name__ == "__main__":
    unittest.main()
