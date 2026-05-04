import numpy as np
import matplotlib.pyplot as plt
import os
import sys

logs = sys.argv[1:] if len(sys.argv) > 1 else sorted(
    f for f in os.listdir() if f.startswith("log_") and f.endswith(".csv")
)

fig, (ax_min, ax_avg) = plt.subplots(1, 2, figsize=(12, 5), sharex=True, sharey=True)
all_y = []
for f in logs:
    data = np.genfromtxt(f, delimiter=",", dtype=float, skip_header=1)
    if data.ndim == 1 or data.size == 0:
        continue
    label = f.removeprefix("log_").removesuffix(".csv")
    hours = data[:, 0] / 3600.0
    ax_min.plot(hours, data[:, 1], label=label)
    ax_avg.plot(hours, data[:, 2], label=label)
    all_y.append(data[:, 1])
    all_y.append(data[:, 2])

if all_y:
    flat = np.concatenate(all_y)
    y_lo = np.percentile(flat, 25)
    y_hi = flat.max()
    pad = 0.05 * (y_hi - y_lo)
    ax_min.set_ylim(y_lo - pad, y_hi + pad)

ax_min.set_title("min score (cal/mol)")
ax_min.set_xlabel("elapsed (hr)")
ax_avg.set_title("avg score (cal/mol)")
ax_avg.set_xlabel("elapsed (hr)")
ax_min.legend(fontsize="small")
plt.tight_layout()
plt.show()
