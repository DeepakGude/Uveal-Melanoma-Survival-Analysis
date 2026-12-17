"""Fast tests using synthetic records; no TCGA data required."""
import unittest
import numpy as np
import pandas as pd
from src.data_preprocessing import validate_cohort, filter_expression
from src.modeling import get_folds, fold_features
from src.survival_analysis import auc_at


class CohortTests(unittest.TestCase):
    def setUp(self):
        self.base = pd.DataFrame({"patient_id": ["P1", "P2", "P3"],
                                 "sample_id": ["S1", "S2", "S3"],
                                 "pfs_months": [1., np.nan, 3.], "pfs_event": [0, 1, 1],
                                 "os_months": [4., 2., 5.], "os_event": [0, 1, 0],
                                 "metastasis_months": [4., -4 / 30.44, 2.], "metastasis_event": [0, 1, 1]})
        self.expression = pd.DataFrame({"G": [1., 2., 3.]}, index=self.base.sample_id)

    def test_pre_diagnosis_exclusion_is_endpoint_specific(self):
        eligible = validate_cohort(self.base, self.expression)
        self.assertEqual(list(eligible.patient_id), ["P1", "P3"])
        self.assertEqual(len(self.base), 3)
        self.assertLess(self.base.loc[1, "metastasis_months"], 0)

    def test_misalignment_rejected(self):
        with self.assertRaises(AssertionError):
            validate_cohort(self.base, self.expression.iloc[::-1])

    def test_duplicate_patient_rejected(self):
        self.base.loc[1, "patient_id"] = "P1"
        with self.assertRaises(AssertionError):
            validate_cohort(self.base, self.expression)

    def test_invalid_event_rejected(self):
        self.base.loc[0, "pfs_event"] = 2
        with self.assertRaises(AssertionError):
            validate_cohort(self.base, self.expression)

    def test_negative_pfs_rejected(self):
        self.base.loc[0, "pfs_months"] = -1
        with self.assertRaises(AssertionError):
            validate_cohort(self.base, self.expression)

    def test_infinite_expression_rejected(self):
        self.expression.iloc[0, 0] = np.inf
        with self.assertRaises(AssertionError):
            validate_cohort(self.base, self.expression)

    def test_expression_filter(self):
        expr = pd.DataFrame({"XIST": [3., 4.], "zero": [0., 0.], "G": [0., 1.]})
        self.assertEqual(list(filter_expression(expr).columns), ["G"])


class ModelingTests(unittest.TestCase):
    def test_repeated_folds_disjoint_and_complete(self):
        event = np.tile([0, 1], 10)
        folds = get_folds(event, 2)
        self.assertEqual(len(folds), 10)
        for _, tr, te in folds:
            self.assertFalse(set(tr) & set(te))
            self.assertEqual(len(tr) + len(te), len(event))
        for repeat in range(2):
            held = np.concatenate([te for r, _, te in folds if r == repeat])
            np.testing.assert_array_equal(np.sort(held), np.arange(len(event)))

    def test_held_out_values_do_not_change_training_features(self):
        rng = np.random.default_rng(42)
        genes = pd.DataFrame(rng.normal(size=(30, 25)))
        chr3 = np.tile([0., 1.], 15)
        tr, te = np.arange(24), np.arange(24, 30)
        train1, test1 = fold_features(genes, chr3, tr, te, n_drop=3)
        perturbed = genes.copy()
        perturbed.iloc[te] += 100
        train2, test2 = fold_features(perturbed, chr3, tr, te, n_drop=3)
        np.testing.assert_allclose(train1, train2)
        self.assertFalse(np.allclose(test1, test2))
        self.assertEqual(list(train1.columns), ["pc1", "pc2", "pc3", "chr3"])

    def test_horizon_auc(self):
        t = np.array([1., 2., 9., 10.]); e = np.array([1, 0, 1, 0])
        self.assertEqual(auc_at(5, t, e, np.array([4., 100., 1., 2.])), 1.)
        self.assertEqual(auc_at(5, t, e, np.ones(4)), .5)
        self.assertTrue(np.isnan(auc_at(0, t, e, np.ones(4))))


if __name__ == "__main__":
    unittest.main()
