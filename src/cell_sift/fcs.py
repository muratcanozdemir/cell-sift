"""A minimal reader for FCS flow cytometry files: one data set, float, double or whole-byte integers."""

import numpy as np


def read(raw):
    """(events x parameters, parameter names) from the bytes of an FCS file."""
    start, end = int(raw[10:18]), int(raw[18:26])
    text = raw[start : end + 1].decode("latin1")
    fields = text[1:].split(text[0])
    keys = {k.upper(): v for k, v in zip(fields[::2], fields[1::2])}
    # Large files leave the data offsets out of the header and give them as keywords
    first = int(raw[26:34].strip() or 0) or int(keys["$BEGINDATA"])
    last = int(raw[34:42].strip() or 0) or int(keys["$ENDDATA"])
    events, width = int(keys["$TOT"]), int(keys["$PAR"])
    order = "<" if keys["$BYTEORD"].startswith("1,2") else ">"
    datatype = keys["$DATATYPE"]
    kind = f"u{int(keys['$P1B']) // 8}" if datatype == "I" else {"F": "f4", "D": "f8"}[datatype]
    data = np.frombuffer(raw[first : last + 1], order + kind, count=events * width)
    # The stain name (FITC-A) where the file has one, else the detector name (FL1-A)
    names = [keys.get(f"$P{i}S") or keys[f"$P{i}N"] for i in range(1, width + 1)]
    return data.reshape(events, width).astype(float), names
