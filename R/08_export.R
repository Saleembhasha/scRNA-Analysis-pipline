import os
import shutil
import uuid

def safe_write_h5ad(adata, out_path):
    """
    Safely write AnnData object to disk using local /tmp to avoid NFS/HDF5 issues.
    """

    # Unique temp file in local disk
    tmp_file = f"/tmp/{uuid.uuid4().hex}.h5ad"

    try:
        # --- Clean problematic fields (very important) ---
        if hasattr(adata, "uns"):
            adata.uns = {}

        for col in adata.obs.columns:
            if str(adata.obs[col].dtype) == "category":
                adata.obs[col] = adata.obs[col].astype(str)

        # --- Write to local temp (fast + safe) ---
        adata.write_h5ad(tmp_file)

        # --- Remove existing output if present ---
        if os.path.exists(out_path):
            os.remove(out_path)

        # --- Move to final location (atomic) ---
        shutil.move(tmp_file, out_path)

        print(f"✅ Successfully wrote: {out_path}")

    except Exception as e:
        # Cleanup temp file
        if os.path.exists(tmp_file):
            os.remove(tmp_file)

        # FAIL HARD (important for Nextflow)
        raise RuntimeError(f"❌ Failed to write h5ad: {e}")