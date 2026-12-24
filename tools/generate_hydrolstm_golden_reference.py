"""Generate an independent synthetic HydroLSTM regression fixture.

Reference engine: torch.nn.LSTMCell.
No production adapter import or pretrained checkpoint required.
"""
from pathlib import Path
import json
import numpy as np
import torch

SEED = 20261223
N = 80

torch.set_num_threads(1)
torch.use_deterministic_algorithms(True)

rng = np.random.default_rng(SEED)

# Distinct forcing sequences with nontrivial temporal history.
pr = rng.uniform(0.0, 15.0, N)
pr[::4] = 0.0
pet = rng.uniform(0.5, 5.0, N)

# Synthetic parameters in HydroLSTM gate order: f, i, o, g.
p = {
    "weight_input": rng.uniform(-0.12, 0.12, (4, 66)).astype(np.float32),
    "weight_recur": np.array([0.35, -0.45, 0.55, -0.65], dtype=np.float32),
    "bias": np.array([-0.35, 0.45, 0.15, -0.25], dtype=np.float32),
    "reg_weight": np.float32(1.75),
    "reg_bias": np.float32(-0.20),
    "x_mean": rng.uniform(0.3, 2.0, 66),
    "x_range": rng.uniform(4.0, 12.0, 66),
    "y_mean": 1.25,
    "y_range": 6.50,
}

# Independent feature construction using explicit historical indices.
features = []
for t in range(N):
    rainfall = [
        pr[t-k] if t >= k else 0.0
        for k in range(33)
    ]
    evaporation = [
        pet[t-k] if t >= k else 0.0
        for k in range(33)
    ]
    features.append(rainfall + evaporation)

x = torch.tensor(
    (np.asarray(features) - p["x_mean"]) / p["x_range"],
    dtype=torch.float32,
)

# PyTorch expects i, f, g, o.
# HydroLSTM stores f, i, o, g.
order = [1, 0, 3, 2]

cell = torch.nn.LSTMCell(
    input_size=66,
    hidden_size=1,
    bias=True,
)

with torch.no_grad():
    cell.weight_ih.copy_(
        torch.from_numpy(p["weight_input"][order])
    )
    cell.weight_hh.copy_(
        torch.from_numpy(p["weight_recur"][order].reshape(4, 1))
    )
    cell.bias_ih.copy_(
        torch.from_numpy(p["bias"][order])
    )
    cell.bias_hh.zero_()

cell.eval()

h = torch.zeros((1, 1), dtype=torch.float32)
c = torch.zeros((1, 1), dtype=torch.float32)

expected = []

with torch.no_grad():
    for row in x:
        h, c = cell(row.reshape(1, 66), (h, c))
        q = h * float(p["reg_weight"]) + float(p["reg_bias"])
        runoff = float(q.item()) * p["y_range"] + p["y_mean"]
        expected.append(runoff)

assert len(expected) == N
assert np.isfinite(expected).all()

fixture = {
    "provenance": {
        "reference_engine": "torch.nn.LSTMCell",
        "torch_version": str(torch.__version__),
        "numpy_version": np.__version__,
        "seed": SEED,
        "synthetic_parameters": True,
        "production_adapter_imported": False,
        "hydrolstm_gate_order": ["f", "i", "o", "g"],
        "pytorch_gate_order": ["i", "f", "g", "o"],
        "feature_order": "PP(t..t-32), PET(t..t-32)",
        "cold_start": "raw zero forcing history",
        "initial_state": "zero hidden and cell states",
    },
    "parameters": {
        k: np.asarray(v).tolist()
        for k, v in p.items()
    },
    "pr": pr.tolist(),
    "pet": pet.tolist(),
    "expected_mrro": expected,
}

root = Path(__file__).resolve().parents[1]
target = root / "tests/fixtures/hydrolstm/golden_reference.json"
target.parent.mkdir(parents=True, exist_ok=True)

if target.exists():
    raise FileExistsError(f"Refusing to overwrite {target}")

target.write_text(
    json.dumps(fixture, indent=2, allow_nan=False) + "\n",
    encoding="utf-8",
)

print("PASS: Independent golden reference generated")
print("Reference:", fixture["provenance"]["reference_engine"])
print("Timesteps:", N)
print("Minimum runoff:", min(expected))
print("Maximum runoff:", max(expected))
print("Output:", target)
