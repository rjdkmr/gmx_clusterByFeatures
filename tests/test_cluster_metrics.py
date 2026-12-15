import importlib.util
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import numpy as np


spec = importlib.util.spec_from_file_location(
    "cluster", Path(__file__).resolve().parents[1] / "src" / "cluster.py"
)
cluster = importlib.util.module_from_spec(spec)
spec.loader.exec_module(cluster)


class ClusterMetricsTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.feature_file = Path(self.tmp.name) / "features.xvg"

    def write_features(self, count):
        with self.feature_file.open("w") as stream:
            for i in range(count):
                value = (10 if i >= count // 2 else 0) + (i % 50) * 0.01
                stream.write(f"{i} {value}\n")
            stream.write("&\n")

    def model(self, **kwargs):
        return cluster.DoClustering(str(self.feature_file), nFeatures=1, **kwargs)

    def test_gaussian_mixture_uses_within_cluster_sum_of_squares(self):
        self.write_features(100)
        model = self.model(algo="gmixture", silhouette_score_sample_size=-1)
        model.calculate_clusters(1)
        model.calculate_clusters(2)
        labels = np.asarray(model.get_labels(2))
        expected = sum(
            np.sum((model.features[labels == label] -
                    model.features[labels == label].mean(axis=0)) ** 2)
            for label in np.unique(labels)
        )
        self.assertAlmostEqual(model.sse[2], expected)
        self.assertGreater(model.get_cluster_metrics(2)[0], 95)

    def test_silhouette_percentage_and_all_frames(self):
        self.write_features(100)
        for percentage, expected in ((12.5, 13), (-1, None), (100, None)):
            with self.subTest(percentage=percentage):
                model = self.model(silhouette_score_sample_size=percentage)
                with mock.patch.object(cluster.metrics, "silhouette_score", return_value=0.5) as score:
                    model.calculate_clusters(2)
                self.assertEqual(score.call_args.kwargs["sample_size"], expected)

    def test_percentage_uses_full_frame_count_above_10000(self):
        self.write_features(10001)
        model = self.model(silhouette_score_sample_size=5)
        self.assertEqual(model.silhouette_score_sample_size, 501)
        self.assertIsNone(self.model(silhouette_score_sample_size=-1).silhouette_score_sample_size)

    def test_invalid_silhouette_percentage(self):
        self.write_features(20)
        for value in (0, -2, 101, float("nan")):
            with self.subTest(value=value), self.assertRaisesRegex(ValueError, "silhouette"):
                self.model(silhouette_score_sample_size=value)

    def test_sample_too_small_for_cluster_count(self):
        self.write_features(20)
        model = self.model(silhouette_score_sample_size=10)
        with self.assertRaisesRegex(ValueError, "sil_ssize"):
            model.calculate_clusters(2)

    def test_zero_total_variance_has_explicit_error(self):
        self.feature_file.write_text("0 1\n1 1\n2 1\n&\n")
        model = self.model(silhouette_score_sample_size=-1)
        model.calculate_clusters(1)
        with self.assertRaisesRegex(ValueError, "zero total variance"):
            model.get_cluster_metrics(1)

    def test_zero_within_cluster_variance_has_infinite_f_statistic(self):
        self.feature_file.write_text("0 0\n1 0\n2 10\n3 10\n&\n")
        model = self.model(silhouette_score_sample_size=-1)
        model.calculate_clusters(1)
        model.calculate_clusters(2)
        self.assertEqual(model.get_cluster_metrics(2)[1], float("inf"))


if __name__ == "__main__":
    unittest.main()
