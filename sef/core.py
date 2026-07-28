"""
SEF: Structural Environment Fingerprint.
=========================================
A 21-dimensional structural environment descriptor from ProteinMPNN inverse folding probabilities.

Usage:
    from sef import compute_sef, get_native_sequence

    native_seq = get_native_sequence("structure.pdb", chain="A")
    sef_matrix = compute_sef("structure.pdb", chain="A")
    # sef_matrix: [L, 21] numpy array
"""
import subprocess
import tempfile
import os
import shutil
from pathlib import Path
import numpy as np

# ─── Constants ───
AA_ORDER = "ACDEFGHIKLMNPQRSTVWY"
THREE_TO_ONE = {
    'ALA': 'A', 'CYS': 'C', 'ASP': 'D', 'GLU': 'E', 'PHE': 'F',
    'GLY': 'G', 'HIS': 'H', 'ILE': 'I', 'LYS': 'K', 'LEU': 'L',
    'MET': 'M', 'ASN': 'N', 'PRO': 'P', 'GLN': 'Q', 'ARG': 'R',
    'SER': 'S', 'THR': 'T', 'VAL': 'V', 'TRP': 'W', 'TYR': 'Y',
    'MSE': 'M',
}
AA_TO_IDX = {aa: i for i, aa in enumerate(AA_ORDER)}

# ─── Public API ───

def get_native_sequence(pdb_path, chain="A"):
    """Extract amino acid sequence from PDB CA atom records.

    Args:
        pdb_path: Path to PDB file.
        chain: Chain identifier (default: "A").

    Returns:
        str: Amino acid sequence (one-letter codes).
    """
    residues = {}
    with open(pdb_path) as f:
        for line in f:
            if line.startswith("ATOM") and line[13:15].strip() == "CA":
                chain_id = line[21:22].strip()
                if chain_id == chain or chain == "*":
                    resnum = int(line[22:26].strip())
                    residues[resnum] = THREE_TO_ONE.get(line[17:20].strip(), 'X')
    sorted_keys = sorted(residues.keys())
    return "".join(residues[k] for k in sorted_keys)


def compute_sef(pdb_path, chain="A",
                mpnn_dir=None,
                model_weights="soluble",
                model_name="v_48_020",
                temperature=0.1,
                seed=42):
    """Compute SEF for a PDB structure using ProteinMPNN.

    Requires ProteinMPNN installed and GPU available.

    Args:
        pdb_path: Path to PDB file.
        chain: Chain identifier (default: "A").
        mpnn_dir: Path to ProteinMPNN installation. If None, looks for
                  PROTEINMPNN_DIR environment variable or defaults to
                  a common installation path.
        model_weights: "soluble" or "vanilla" (default: "soluble").
        model_name: Model checkpoint name (default: "v_48_020").
        temperature: Sampling temperature (default: 0.1).
        seed: Random seed (default: 42).

    Returns:
        dict with keys:
            - "sef": numpy array [L, 21] — per-position probability vectors
            - "native_seq": str — native amino acid sequence
            - "pdb_id": str — PDB identifier extracted from filename
    """
    # Resolve ProteinMPNN path
    if mpnn_dir is None:
        mpnn_dir = os.environ.get("PROTEINMPNN_DIR", "")
        if not mpnn_dir:
            # Try common locations
            candidates = [
                os.path.expanduser("~/ProteinMPNN"),
                "/home/zhaoxx/ProteinMPNN",
            ]
            for c in candidates:
                if os.path.exists(c):
                    mpnn_dir = c
                    break
    if not mpnn_dir or not os.path.exists(mpnn_dir):
        raise RuntimeError(
            "ProteinMPNN not found. Set PROTEINMPNN_DIR or pass mpnn_dir=..."
        )

    # Resolve weights
    if model_weights == "soluble":
        weights_dir = os.path.join(mpnn_dir, "soluble_model_weights")
    else:
        weights_dir = os.path.join(mpnn_dir, "vanilla_model_weights")

    if not os.path.exists(os.path.join(weights_dir, f"{model_name}.pt")):
        raise RuntimeError(
            f"Model weights not found: {weights_dir}/{model_name}.pt"
        )

    mpnn_script = os.path.join(mpnn_dir, "protein_mpnn_run.py")
    if not os.path.exists(mpnn_script):
        raise RuntimeError(f"ProteinMPNN script not found: {mpnn_script}")

    # Create temp output directory
    tmp_dir = tempfile.mkdtemp(prefix="sef_mpnn_")
    try:
        cmd = [
            "python", mpnn_script,
            "--pdb_path", pdb_path,
            "--out_folder", tmp_dir,
            "--num_seq_per_target", "1",
            "--sampling_temp", str(temperature),
            "--seed", str(seed),
            "--path_to_model_weights", weights_dir,
            "--model_name", model_name,
            "--batch_size", "1",
            "--save_score", "0",
            "--save_probs", "1",
        ]
        result = subprocess.run(
            cmd, capture_output=True, text=True,
            cwd=mpnn_dir, timeout=300
        )
        if result.returncode != 0:
            raise RuntimeError(
                f"ProteinMPNN failed (code {result.returncode}): "
                f"{result.stderr[:500]}"
            )

        # Load probability output
        probs_dir = os.path.join(tmp_dir, "probs")
        npz_files = list(Path(probs_dir).glob("*.npz"))
        if not npz_files:
            raise RuntimeError("No .npz output found after ProteinMPNN run")

        d = np.load(str(npz_files[0]))
        probs = d["probs"][0]  # [L, 21]

        native_seq = get_native_sequence(pdb_path, chain=chain)
        pdb_id = os.path.splitext(os.path.basename(pdb_path))[0]

        return {
            "sef": probs.astype(np.float32),
            "native_seq": native_seq,
            "pdb_id": pdb_id,
        }
    finally:
        shutil.rmtree(tmp_dir, ignore_errors=True)


def compute_entropy(sef):
    """Compute Shannon entropy for each position from SEF matrix.

    Args:
        sef: [L, 21] probability matrix.

    Returns:
        numpy array [L] of entropy values.
    """
    eps = 1e-10
    return -np.sum(sef * np.log(sef + eps), axis=1)


def compute_max_prob(sef):
    """Compute maximum probability for each position from SEF matrix.

    Args:
        sef: [L, 21] probability matrix.

    Returns:
        numpy array [L] of maximum probability values.
    """
    return np.max(sef, axis=1)


def compute_viable_count(sef, threshold=0.05):
    """Count amino acids with probability above threshold at each position.

    Args:
        sef: [L, 21] probability matrix.
        threshold: Minimum probability to count as "viable" (default: 0.05).

    Returns:
        numpy array [L] of counts.
    """
    return np.sum(sef > threshold, axis=1)
