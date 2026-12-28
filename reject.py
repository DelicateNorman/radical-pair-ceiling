"""Adversarial checks on user-supplied trial certificates."""

from copy import deepcopy
from verify import verify, json, Path

data = json.loads(Path("examples.json").read_text())
for bad in (
    "altered direction",
    "transpose",
    "bad rate",
    "wrong sign",
    "too strong",
    "duplicate",
    "float",
    "replace tensor",
):
    a = deepcopy(data[0])
    if bad == "altered direction":
        a["directions"][0][0] = 1
    if bad == "transpose":
        for z in a["solutions"][0]:
            z[0], z[1] = z[1], z[0]
    if bad == "bad rate":
        a["rate"] = 0
    if bad == "wrong sign":
        a["solutions"][0][0][2] *= -1
    if bad == "too strong":
        a["strict_lower"] = [1, 2]
    if bad == "duplicate":
        a["solutions"][0].append(a["solutions"][0][0])
    if bad == "float":
        a["solutions"][0][0][2] = 1.3
    if bad == "replace tensor":
        a["B"][0][0][0] = 100
    try:
        verify(a)
    except ValueError as e:
        print("rejected", bad, ":", e)
    else:
        raise RuntimeError("unexpected acceptance " + bad)
