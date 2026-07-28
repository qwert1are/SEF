"""
SEF: Structural Environment Fingerprint
=========================================
A 21-dimensional structural environment descriptor derived from
ProteinMPNN inverse folding probabilities.

See the Colab notebook for a complete demo:
https://colab.research.google.com/github/[username]/sef/blob/main/notebooks/sef_demo.ipynb

Installation
------------
    pip install git+https://github.com/[username]/sef.git

or clone and install locally:

    git clone https://github.com/[username]/sef.git
    cd sef
    pip install -e .

Quick Start
-----------
    from sef import compute_sef, get_native_sequence

    native_seq = get_native_sequence("1a16.pdb")
    result = compute_sef("1a16.pdb")
    sef = result["sef"]  # [L, 21] numpy array

Requirements
------------
- Python 3.8+
- numpy, scipy
- ProteinMPNN (https://github.com/dauparas/ProteinMPNN) for computing SEF
- GPU recommended for ProteinMPNN inference (~1-3 sec per enzyme)

Using Pre-computed SEF Data
----------------------------
Pre-computed SEF values for 100 benchmark enzymes are available in the
`data/sef_dataset.json` file. Load with:

    import json, numpy as np
    with open("data/sef_dataset.json") as f:
        data = json.load(f)
    X_sef = np.array(data["X_sef"])  # [36566, 21]
    y = np.array(data["y"])          # catalytic labels

The Colab notebook demonstrates a complete catalytic site prediction
analysis using these pre-computed values — no GPU required.

Citation
--------
If you use SEF in your research, please cite:

    [Author List]. (2026) SEF: a structural environment descriptor
    from inverse folding probabilities. Bioinformatics.

License
-------
MIT License. See LICENSE file.

Data
----
- sef_dataset.json: 36,566 positions × 21 dimensions for 100 enzymes.
- curated_pdb_list.json: M-CSA catalytic residue annotations.
"""
