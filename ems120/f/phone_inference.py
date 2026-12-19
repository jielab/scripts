"""Score the fitted phone CV winner on the assigned device, including sklearn winners."""
import numpy as np
import torch
from sklearn.ensemble import RandomForestRegressor
from sklearn.pipeline import Pipeline


def _lightgbm_tree(root):
    nodes = []

    def visit(node, depth):
        index = len(nodes)
        nodes.append(None)
        if "split_index" not in node:
            nodes[index] = (index, index, 0, 0., node["leaf_value"])
            return index, depth
        if node["decision_type"] != "<=" or node.get("missing_type") == "Zero":
            raise ValueError("Unsupported split in fitted phone LightGBM model")
        left, left_depth = visit(node["left_child"], depth + 1)
        right, right_depth = visit(node["right_child"], depth + 1)
        nodes[index] = (left, right, node["split_feature"], node["threshold"], 0.)
        return index, max(left_depth, right_depth)

    _, depth = visit(root, 0)
    return (np.asarray(values) for values in zip(*nodes)), depth


class PhonePredictor:
    """GPU evaluation of the original finite numeric features and saved coefficients/trees."""

    def __init__(self, model, device):
        self.model = model
        self.device = device
        self.checked = False
        self.kind = type(model).__module__.split(".")[0]
        if self.kind == "xgboost":
            return
        if isinstance(model, Pipeline):
            scaler, fit = model.named_steps["scale"], model.named_steps["model"]
            self.kind = "elastic_net"
            self.linear = [torch.as_tensor(x, dtype=torch.float64, device=device)
                           for x in (scaler.mean_, scaler.scale_, fit.coef_, fit.intercept_)]
            return

        self.is_forest = isinstance(model, RandomForestRegressor)
        if self.is_forest:
            trees = []
            for fitted in model.estimators_:
                tree = fitted.tree_
                indices = np.arange(tree.node_count)
                leaf = tree.children_left == -1
                trees.append(((np.where(leaf, indices, tree.children_left),
                               np.where(leaf, indices, tree.children_right),
                               np.where(leaf, 0, tree.feature), tree.threshold, tree.value[:, 0, 0]),
                              tree.max_depth))
        elif self.kind == "lightgbm":
            dump = model.booster_.dump_model()
            if dump.get("average_output") or dump.get("num_tree_per_iteration", 1) != 1:
                raise ValueError("Expected the fitted LightGBM phone regression objective")
            trees = [_lightgbm_tree(t["tree_structure"]) for t in dump["tree_info"]]
        else:
            raise ValueError(f"Unsupported fitted phone estimator: {type(model).__name__}")

        roots, lefts, rights, features, thresholds, values = [], [], [], [], [], []
        offset = self.depth = 0
        for arrays, depth in trees:
            left, right, feature, threshold, value = arrays
            roots.append(offset)
            lefts.append(left + offset)
            rights.append(right + offset)
            features.append(feature)
            thresholds.append(threshold)
            values.append(value)
            offset += len(left)
            self.depth = max(self.depth, depth)
        self.roots, self.left, self.right, self.feature = [
            torch.as_tensor(x, dtype=torch.long, device=device)
            for x in (roots, np.concatenate(lefts), np.concatenate(rights), np.concatenate(features))]
        self.threshold, self.value = [
            torch.as_tensor(np.concatenate(x), dtype=torch.float64, device=device)
            for x in (thresholds, values)]

    @torch.inference_mode()
    def predict(self, frame):
        if self.kind == "xgboost":
            import xgboost as xgb
            # Explicit booster prediction handles host input and targets its bound CUDA device.
            return self.model.get_booster().predict(xgb.DMatrix(frame, nthread=self.model.n_jobs))
        data = frame.to_numpy(dtype=np.float64)
        if not np.isfinite(data).all():
            raise ValueError("Nonfinite numeric phone features")
        x = torch.as_tensor(data, device=self.device)
        if self.kind == "elastic_net":
            mean, scale, coef, intercept = self.linear
            prediction = ((x - mean) / scale) @ coef + intercept
        else:
            # sklearn trees cast inputs to float32 and store thresholds as double.
            if self.is_forest:
                x = x.float().double()
            rows = torch.arange(len(x), device=self.device)[:, None]
            node = self.roots.expand(len(x), -1)
            for _ in range(self.depth):
                left = x[rows, self.feature[node]] <= self.threshold[node]
                node = torch.where(left, self.left[node], self.right[node])
            leaves = self.value[node]
            prediction = leaves.mean(dim=1) if self.is_forest else leaves.sum(dim=1)
        result = prediction.cpu().numpy()
        if not self.checked and len(result):
            n = min(32, len(frame))
            np.testing.assert_allclose(result[:n], self.model.predict(frame.iloc[:n]),
                                       rtol=1e-8, atol=1e-8,
                                       err_msg="Device scoring disagrees with the saved phone model")
            self.checked = True
        return result
