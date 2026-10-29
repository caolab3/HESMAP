#!/usr/bin/env python3
"""HESMAP cell-level differential effects and complete-ranking GO GSEA."""
from __future__ import annotations
import argparse
import gzip
import os
import subprocess
from collections import defaultdict
from pathlib import Path
from typing import Any, Iterable, Mapping, Sequence
import numpy as np
import pandas as pd
import yaml

AXIS_COMPONENTS = ("fasting_axis", "refeeding_axis", "unexplained")

def log(message):
    print(message, flush=True)

def _bh_adjust(p_values: Sequence[float]) -> np.ndarray:
    values = np.asarray(p_values, dtype=float)
    result = np.full(len(values), np.nan, dtype=float)
    finite = np.isfinite(values)
    if not finite.any():
        return result
    indices = np.flatnonzero(finite)
    local = values[finite]
    order = np.argsort(local)
    ranked = local[order]
    adjusted = ranked * len(ranked) / np.arange(1, len(ranked) + 1)
    adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
    adjusted = np.clip(adjusted, 0, 1)
    restored = np.empty_like(adjusted)
    restored[order] = adjusted
    result[indices] = restored
    return result

def _welch_p(left: np.ndarray, right: np.ndarray) -> np.ndarray:
    from scipy.stats import ttest_ind

    if left.shape[0] < 2 or right.shape[0] < 2:
        return np.full(left.shape[1], np.nan)
    return np.asarray(
        ttest_ind(left, right, axis=0, equal_var=False, nan_policy="omit").pvalue,
        dtype=float,
    )

def _cell_group_matrix(
    cpm: np.ndarray,
    metadata: pd.DataFrame,
    condition: str,
    component: str,
    pseudo: float,
) -> np.ndarray:
    mask = metadata["treatment"].astype(str).eq(condition)
    if component != "pooled":
        mask &= metadata["explanation_component"].astype(str).eq(component)
    return np.log2(cpm[mask.to_numpy()] + pseudo)

def _welch_four_group_interaction(
    disease_u: np.ndarray,
    disease_reference: np.ndarray,
    control_u: np.ndarray,
    control_reference: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """Welch--Satterthwaite p-value for (D_U-D_R)-(H_U-H_R) per gene."""
    from scipy.stats import t as student_t

    groups = (disease_u, disease_reference, control_u, control_reference)
    coefficients = np.asarray([1.0, -1.0, -1.0, 1.0])
    n_features = disease_u.shape[1]
    if any(group.shape[0] < 2 for group in groups):
        return np.full(n_features, np.nan), np.full(n_features, np.nan)
    means = np.vstack([group.mean(axis=0) for group in groups])
    variances = np.vstack([group.var(axis=0, ddof=1) for group in groups])
    sizes = np.asarray([group.shape[0] for group in groups], dtype=float)[:, None]
    effect = np.sum(coefficients[:, None] * means, axis=0)
    variance_terms = variances / sizes
    variance = variance_terms.sum(axis=0)
    denominator = np.sum((variance_terms**2) / (sizes - 1.0), axis=0)
    with np.errstate(divide="ignore", invalid="ignore"):
        degrees_freedom = (variance**2) / denominator
        statistic = effect / np.sqrt(variance)
        p_value = 2.0 * student_t.sf(np.abs(statistic), degrees_freedom)
    zero_variance = variance == 0
    p_value[zero_variance & (effect == 0)] = 1.0
    p_value[zero_variance & (effect != 0)] = 0.0
    invalid = ~np.isfinite(effect) | ~np.isfinite(variance)
    p_value[invalid] = np.nan
    return effect, np.asarray(p_value, dtype=float)

def compute_axis_gene_effects(
    config: Mapping[str, Any],
    cpm: np.ndarray,
    metadata: pd.DataFrame,
    genes: pd.DataFrame,
) -> pd.DataFrame:
    pseudo = float(config["log2fc_pseudocount"])
    parts: list[pd.DataFrame] = []
    for disease in config["target_conditions"]:
        control = str(config["control_by_target"][str(disease)])
        component_effects: dict[str, np.ndarray] = {}
        component_p: dict[str, np.ndarray] = {}
        component_n: dict[str, tuple[int, int]] = {}
        for component in ("pooled", *AXIS_COMPONENTS):
            disease_values = _cell_group_matrix(cpm, metadata, disease, component, pseudo)
            control_values = _cell_group_matrix(cpm, metadata, control, component, pseudo)
            component_effects[component] = disease_values.mean(axis=0) - control_values.mean(axis=0)
            component_p[component] = _welch_p(disease_values, control_values)
            component_n[component] = (disease_values.shape[0], control_values.shape[0])

        did_effects: dict[str, np.ndarray] = {}
        did_p: dict[str, np.ndarray] = {}
        did_n: dict[str, tuple[int, int, int, int]] = {}
        for short, reference in (("fasting", "fasting_axis"), ("refeeding", "refeeding_axis")):
            disease_u = _cell_group_matrix(cpm, metadata, disease, "unexplained", pseudo)
            disease_r = _cell_group_matrix(cpm, metadata, disease, reference, pseudo)
            control_u = _cell_group_matrix(cpm, metadata, control, "unexplained", pseudo)
            control_r = _cell_group_matrix(cpm, metadata, control, reference, pseudo)
            did_effects[short], did_p[short] = _welch_four_group_interaction(
                disease_u, disease_r, control_u, control_r
            )
            did_n[short] = (
                disease_u.shape[0],
                disease_r.shape[0],
                control_u.shape[0],
                control_r.shape[0],
            )

        consistent = (
            (np.sign(did_effects["fasting"]) == np.sign(did_effects["refeeding"]))
            & (np.sign(did_effects["fasting"]) != 0)
        )
        consensus = np.where(
            consistent,
            np.sign(did_effects["fasting"])
            * np.minimum(np.abs(did_effects["fasting"]), np.abs(did_effects["refeeding"])),
            0.0,
        )
        consensus_p = np.maximum(did_p["fasting"], did_p["refeeding"])
        sensitivity_signs: list[np.ndarray] = []
        for sensitivity_pseudo in config["log2fc_pseudocount_sensitivity"]:
            local_dids = []
            for reference in ("fasting_axis", "refeeding_axis"):
                disease_u = _cell_group_matrix(
                    cpm, metadata, disease, "unexplained", float(sensitivity_pseudo)
                )
                disease_r = _cell_group_matrix(
                    cpm, metadata, disease, reference, float(sensitivity_pseudo)
                )
                control_u = _cell_group_matrix(
                    cpm, metadata, control, "unexplained", float(sensitivity_pseudo)
                )
                control_r = _cell_group_matrix(
                    cpm, metadata, control, reference, float(sensitivity_pseudo)
                )
                local_dids.append(
                    (disease_u.mean(axis=0) - disease_r.mean(axis=0))
                    - (control_u.mean(axis=0) - control_r.mean(axis=0))
                )
            local_consistent = (
                (np.sign(local_dids[0]) == np.sign(local_dids[1]))
                & (np.sign(local_dids[0]) != 0)
            )
            local_consensus = np.where(
                local_consistent,
                np.sign(local_dids[0]) * np.minimum(np.abs(local_dids[0]), np.abs(local_dids[1])),
                0.0,
            )
            sensitivity_signs.append(np.sign(local_consensus))

        frame = genes[["gene", "gene_upper"]].copy()
        frame.insert(0, "condition", str(disease))
        frame["pooled_observed_log2fc"] = component_effects["pooled"]
        frame["fasting_axis_log2fc"] = component_effects["fasting_axis"]
        frame["refeeding_axis_log2fc"] = component_effects["refeeding_axis"]
        frame["unexplained_log2fc"] = component_effects["unexplained"]
        frame["did_unexplained_vs_fasting"] = did_effects["fasting"]
        frame["did_unexplained_vs_refeeding"] = did_effects["refeeding"]
        frame["axis_direction_consistent"] = consistent
        frame["axis_consensus_did"] = consensus
        frame["pooled_p_value"] = component_p["pooled"]
        frame["fasting_p_value"] = component_p["fasting_axis"]
        frame["refeeding_p_value"] = component_p["refeeding_axis"]
        frame["unexplained_p_value"] = component_p["unexplained"]
        frame["did_fasting_p_value"] = did_p["fasting"]
        frame["did_refeeding_p_value"] = did_p["refeeding"]
        frame["axis_consensus_intersection_p_value"] = consensus_p
        for p_column in (
            "pooled_p_value",
            "fasting_p_value",
            "refeeding_p_value",
            "unexplained_p_value",
            "did_fasting_p_value",
            "did_refeeding_p_value",
            "axis_consensus_intersection_p_value",
        ):
            frame[p_column.replace("p_value", "raw_p_value")] = frame[p_column]
            frame[p_column.replace("p_value", "fdr")] = _bh_adjust(frame[p_column])
            frame[p_column.replace("p_value", "raw_p_significant")] = frame[p_column].lt(
                float(config["raw_p_threshold"])
            )
        frame["axis_pseudocount_direction_stable"] = np.all(
            np.vstack(sensitivity_signs) == sensitivity_signs[0], axis=0
        )
        for component, (n_disease, n_control) in component_n.items():
            frame[f"n_{component}_cells_disease"] = n_disease
            frame[f"n_{component}_cells_healthy"] = n_control
        for short, (n_du, n_dr, n_hu, n_hr) in did_n.items():
            frame[f"n_did_{short}_disease_unexplained_cells"] = n_du
            frame[f"n_did_{short}_disease_reference_cells"] = n_dr
            frame[f"n_did_{short}_healthy_unexplained_cells"] = n_hu
            frame[f"n_did_{short}_healthy_reference_cells"] = n_hr
        frame["independent_unit"] = "cell"
        frame["axis_definition"] = (
            "frozen P6 labels; cell-level U-vs-F and U-vs-R disease-control DiDs; "
            "four-group Welch-Satterthwaite interaction p-values; consensus is smaller "
            "absolute DiD when signs agree and uses the larger raw interaction p-value"
        )
        parts.append(frame)
    return pd.concat(parts, ignore_index=True)

def _read_selected_h5ad_rows(
    h5ad_path: Path,
    layer: str,
    row_indices: Sequence[int],
    n_genes: int,
) -> Any:
    import h5py
    from scipy import sparse

    selected_rows = np.asarray(row_indices, dtype=np.int64)
    rows = []
    with h5py.File(h5ad_path, "r") as handle:
        matrix = handle[layer]
        encoding = matrix.attrs.get("encoding-type", "csr_matrix")
        if isinstance(encoding, bytes):
            encoding = encoding.decode()
        if str(encoding) != "csr_matrix":
            raise ValueError(
                f"Expected CSR H5AD {layer}, found encoding {encoding!r}"
            )
        indptr = np.asarray(matrix["indptr"][:], dtype=np.int64)
        for number, row in enumerate(selected_rows, start=1):
            start, end = int(indptr[row]), int(indptr[row + 1])
            data = np.asarray(matrix["data"][start:end], dtype=np.float32)
            indices = np.asarray(matrix["indices"][start:end], dtype=np.int32)
            rows.append(
                sparse.csr_matrix(
                    (data, indices, np.asarray([0, len(data)], dtype=np.int32)),
                    shape=(1, n_genes),
                )
            )
            if number % 500 == 0:
                log(
                    f"Read {number:,}/{len(selected_rows):,} selected H5AD "
                    f"layers/counts rows"
                )
    result = sparse.vstack(rows, format="csr")
    result.sum_duplicates()
    result.eliminate_zeros()
    return result

def _sparse_log_variance(counts: Any, target_sum: float = 10_000.0) -> np.ndarray:
    library = np.asarray(counts.sum(axis=1)).ravel().astype(float)
    normalized = counts.multiply(
        (target_sum / np.maximum(library, 1.0))[:, None]
    ).tocsr()
    normalized.data = np.log1p(normalized.data)
    mean = np.asarray(normalized.sum(axis=0)).ravel() / counts.shape[0]
    squared = normalized.copy()
    squared.data **= 2
    mean_sq = np.asarray(squared.sum(axis=0)).ravel() / counts.shape[0]
    return np.maximum(mean_sq - mean**2, 0.0)

def load_go_registry(path_value: str) -> tuple[dict[str, str], set[str], dict[str, str], dict[str, set[str]], dict[str, str]]:
    path = Path(path_value)
    alt_to_primary: dict[str, str] = {}
    valid_go: set[str] = set()
    names: dict[str, str] = {}
    namespaces: dict[str, str] = {}
    parents: dict[str, set[str]] = defaultdict(set)
    current: dict[str, Any] | None = None

    def finish() -> None:
        nonlocal current
        if not current or not current.get("id"):
            current = None
            return
        go_id = str(current["id"])
        names[go_id] = str(current.get("name", ""))
        namespaces[go_id] = str(current.get("namespace", ""))
        if namespaces[go_id] in {
            "biological_process",
            "molecular_function",
            "cellular_component",
        } and not current.get("obsolete", False):
            valid_go.add(go_id)
            parents[go_id].update(map(str, current.get("parents", [])))
        for alt_id in current.get("alt_ids", []):
            alt_to_primary[str(alt_id)] = go_id
        current = None

    with (gzip.open(path, "rt", encoding="utf-8", errors="replace") if str(path).endswith(".gz") else path.open("r", encoding="utf-8", errors="replace")) as handle:
        for raw in handle:
            line = raw.rstrip("\n\r")
            if line == "[Term]":
                finish()
                current = {"alt_ids": [], "parents": [], "obsolete": False}
                continue
            if line.startswith("["):
                finish()
                continue
            if current is None:
                continue
            if line.startswith("id: GO:"):
                current["id"] = line[4:].strip()
            elif line.startswith("name: "):
                current["name"] = line[6:].strip()
            elif line.startswith("namespace: "):
                current["namespace"] = line[11:].strip()
            elif line.startswith("alt_id: GO:"):
                current["alt_ids"].append(line[8:].strip())
            elif line.startswith("is_a: GO:"):
                current["parents"].append(line[6:].split()[0])
            elif line.startswith("relationship: part_of GO:"):
                current["parents"].append(line.split()[2])
            elif line.startswith("is_obsolete: "):
                current["obsolete"] = line[13:].strip().lower() == "true"
    finish()
    canonical_parents = {
        go_id: {
            alt_to_primary.get(parent, parent)
            for parent in values
            if alt_to_primary.get(parent, parent) in valid_go
        }
        for go_id, values in parents.items()
        if go_id in valid_go
    }
    return alt_to_primary, valid_go, names, canonical_parents, namespaces

def load_go_signatures(
    config: Mapping[str, Any],
    axis_genes: pd.DataFrame,
) -> tuple[pd.DataFrame, dict[str, list[str]]]:
    alt_to_primary, valid_go, names, parents, namespaces = load_go_registry(
        str(config["go_obo_path"])
    )
    axis_universe = set(axis_genes["gene_upper"].astype(str))
    analysis_universe = axis_universe
    direct: dict[str, set[str]] = defaultdict(set)
    opener = gzip.open if str(config["gaf_path"]).endswith(".gz") else open
    with opener(config["gaf_path"], "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith("!"):
                continue
            fields = line.rstrip("\n\r").split("\t")
            if len(fields) < 9 or fields[8] not in {"P", "F", "C"} or "NOT" in fields[3].split("|"):
                continue
            go_id = alt_to_primary.get(fields[4], fields[4])
            gene = fields[2].upper()
            if go_id in valid_go and gene in analysis_universe:
                direct[go_id].add(gene)
    ancestor_cache: dict[str, set[str]] = {}

    def ancestors(go_id: str, active: set[str] | None = None) -> set[str]:
        if go_id in ancestor_cache:
            return ancestor_cache[go_id]
        active = set() if active is None else set(active)
        if go_id in active:
            return set()
        active.add(go_id)
        values: set[str] = set()
        for parent in parents.get(go_id, set()):
            values.add(parent)
            values.update(ancestors(parent, active))
        ancestor_cache[go_id] = values
        return values

    propagated: dict[str, set[str]] = defaultdict(set)
    for go_id, values in direct.items():
        propagated[go_id].update(values)
        for parent in ancestors(go_id):
            propagated[parent].update(values)
    minimum = int(config["gsea_min_size"])
    maximum = int(config["gsea_max_size"])
    signatures = {
        go_id: sorted(values)
        for go_id, values in propagated.items()
        if go_id in valid_go and minimum <= len(values) <= maximum
    }
    terms = pd.DataFrame(
        [
            {
                "go_id": go_id,
                "go_term": names.get(go_id, go_id),
                "namespace": namespaces.get(go_id, ""),
                "signature_size": len(signatures[go_id]),
            }
            for go_id in sorted(signatures)
        ]
    )
    return terms, signatures

def run_prerank(
    config: Mapping[str, Any],
    genes: Sequence[str],
    scores: Sequence[float],
    signatures: Mapping[str, Sequence[str]],
    seed_offset: int,
) -> pd.DataFrame:
    import gseapy as gp

    columns = [
        "go_id",
        "es",
        "nes",
        "nominal_p",
        "raw_p_value",
        "fdr",
        "leading_edge_genes",
        "enrichment_status",
        "input_signature_size",
    ]
    ranked = pd.DataFrame(
        {"gene": [str(value).upper() for value in genes], "score": np.asarray(scores, dtype=float)}
    ).replace([np.inf, -np.inf], np.nan).dropna()
    ranked = ranked.sort_values(["score", "gene"], ascending=[False, True], kind="stable")
    ranked = ranked.drop_duplicates("gene", keep="first")
    score_lookup = dict(zip(ranked["gene"], ranked["score"].astype(float)))
    raw_scale = max(float(ranked["score"].abs().max()) if len(ranked) else 0.0, 1.0)
    tolerance = max(1e-12, raw_scale * 1e-10)
    values = ranked["score"].to_numpy(copy=True)
    nonzero = np.abs(values[np.abs(values) > tolerance])
    jitter = max(
        (float(nonzero.min()) if nonzero.size else raw_scale) * 1e-12,
        np.finfo(float).eps * raw_scale * 16,
    )
    start = 0
    while start < len(values):
        stop = start + 1
        while stop < len(values) and values[stop] == values[start]:
            stop += 1
        width = stop - start
        if width > 1:
            values[start:stop] += (
                np.arange(width - 1, -1, -1) - (width - 1) / 2
            ) * jitter
        start = stop
    ranked["score"] = values
    eligible = {
        key: sorted({str(gene).upper() for gene in gene_set if str(gene).upper() in score_lookup})
        for key, gene_set in signatures.items()
    }
    eligible = {
        key: values
        for key, values in eligible.items()
        if int(config["gsea_min_size"]) <= len(values) <= int(config["gsea_max_size"])
    }
    usable = {
        key: values
        for key, values in eligible.items()
        if any(abs(score_lookup[gene]) > tolerance for gene in values)
    }
    structural_zero = sorted(set(eligible).difference(usable))

    def status_rows(keys: Iterable[str], status: str, zero: bool) -> pd.DataFrame:
        return pd.DataFrame(
            [
                {
                    "go_id": key,
                    "es": 0.0 if zero else np.nan,
                    "nes": 0.0 if zero else np.nan,
                    "nominal_p": np.nan,
                    "raw_p_value": np.nan,
                    "fdr": np.nan,
                    "leading_edge_genes": "",
                    "enrichment_status": status,
                    "input_signature_size": len(eligible.get(key, [])),
                }
                for key in keys
            ],
            columns=columns,
        )

    zero_rows = status_rows(structural_zero, "term_structural_zero", True)
    if not usable or len(ranked) < 3 or np.unique(ranked["score"]).size < 3:
        undefined = status_rows(sorted(usable), "insufficient_rank_signal", False)
        return pd.concat([zero_rows, undefined], ignore_index=True)
    try:
        result = gp.prerank(
            rnk=ranked,
            gene_sets=usable,
            min_size=int(config["gsea_min_size"]),
            max_size=int(config["gsea_max_size"]),
            permutation_num=int(config["gsea_permutations"]),
            outdir=None,
            seed=int(config["seed"]) + int(seed_offset),
            threads=int(config["gsea_threads"]),
            no_plot=True,
            verbose=False,
        ).res2d.copy()
    except BaseException as exc:
        if isinstance(exc, (KeyboardInterrupt, SystemExit)):
            raise
        log(f"GSEA failed for seed offset {seed_offset}: {type(exc).__name__}: {exc}")
        failure = status_rows(sorted(usable), "gsea_failed", False)
        return pd.concat([zero_rows, failure], ignore_index=True)
    result = result.rename(
        columns={
            "Term": "go_id",
            "ES": "es",
            "NES": "nes",
            "NOM p-val": "nominal_p",
            "FDR q-val": "fdr",
            "Lead_genes": "leading_edge_genes",
        }
    )
    if "go_id" not in result.columns:
        result = result.reset_index().rename(columns={"index": "go_id"})
    for column in ("es", "nes", "nominal_p", "fdr"):
        result[column] = pd.to_numeric(result[column], errors="coerce")
    result["raw_p_value"] = result["nominal_p"]
    result["enrichment_status"] = "estimated"
    result["input_signature_size"] = result["go_id"].astype(str).map(
        {key: len(values) for key, values in eligible.items()}
    )
    returned = set(result["go_id"].astype(str))
    missing = status_rows(sorted(set(usable).difference(returned)), "gsea_no_result", False)
    return pd.concat([zero_rows, result[columns], missing], ignore_index=True)

def _decode(values):
    return np.asarray([v.decode() if isinstance(v, bytes) else str(v) for v in values], dtype=object)


def extract_rds_counts(path, metadata, work, config, library):
    from scipy import io

    request = work / 'requested_cells.txt'
    request.write_text('\n'.join(metadata['cell'].astype(str))+'\n')
    helper = work / 'read_counts.R'
    helper.write_text(r'''
args <- commandArgs(TRUE)
.libPaths(c(args[[8]], .libPaths()))
suppressPackageStartupMessages({library(SeuratObject);library(Matrix)})
source <- readRDS(args[[1]])
requested <- readLines(args[[2]],warn=FALSE)
counts <- LayerData(source[["RNA"]],layer="counts")[,requested,drop=FALSE]
rm(source);invisible(gc())
library_size <- Matrix::colSums(counts)
gene_total <- Matrix::rowSums(counts)
gene_detection <- Matrix::rowSums(counts>0)/ncol(counts)
normalized <- counts %*% Matrix::Diagonal(x=10000/library_size)
normalized@x <- log1p(normalized@x)
gene_mean <- Matrix::rowMeans(normalized)
squared <- normalized
squared@x <- squared@x^2
gene_variance <- pmax(Matrix::rowMeans(squared)-gene_mean^2,0)
eligible <- gene_total>=as.numeric(args[[6]]) & gene_detection>=as.numeric(args[[7]]) & is.finite(gene_variance)
selected <- counts[which(eligible),,drop=FALSE]
invisible(Matrix::writeMM(Matrix::t(selected),args[[3]]))
writeLines(rownames(selected),args[[4]])
writeLines(colnames(selected),args[[5]])
''')
    matrix = work / 'counts.mtx'
    genes = work / 'gene_names.txt'
    cells = work / 'cell_names.txt'
    environment = dict(os.environ)
    environment.update({'OMP_NUM_THREADS':'1','OPENBLAS_NUM_THREADS':'1','MKL_NUM_THREADS':'1',
                        'VECLIB_MAXIMUM_THREADS':'1','KMP_USE_SHM':'0'})
    subprocess.run(['Rscript',str(helper),str(path),str(request),str(matrix),str(genes),str(cells),
                    str(config['min_gene_total_counts']),str(config['min_gene_detection_fraction']),
                    str(library)],env=environment,check=True)
    counts=io.mmread(matrix).tocsr().astype(np.float32)
    gene_names=_decode(genes.read_text().splitlines())
    for temporary in [helper,matrix,request,genes,cells]:
        temporary.unlink()
    return counts,pd.DataFrame({'gene':gene_names,'gene_upper':np.char.upper(gene_names.astype(str))})


def prepare_counts(cfg, path, mapping, work, root):
    de=cfg['differential']
    metadata=pd.read_csv(mapping,dtype={'cell':str,'sample_id':str,'donor':str,'patient_id':str,'treatment':str})
    metadata=metadata[pd.to_numeric(metadata['nFeature_RNA']).ge(int(de['min_features']))].copy()
    metadata['condition_order']=metadata['treatment'].map({v:i for i,v in enumerate(de['condition_order'])})
    if cfg['input']['format']=='seurat_rds':
        metadata=metadata.sort_values(['condition_order','patient_id','sample_id','cell'],kind='stable').reset_index(drop=True)
        counts,genes=extract_rds_counts(path,metadata,work,de,root/'parameters/library')
    else:
        import h5py
        with h5py.File(path,'r') as handle:
            cells=_decode(handle['obs/_index'][:])
            gene_names=_decode(handle['var/_index'][:])
        positions={cell:i for i,cell in enumerate(cells)}
        metadata['h5ad_row']=metadata['cell'].map(positions)
        fields=['condition_order','h5ad_row','cell']
        if cfg['species']=='human':fields=['condition_order','donor','sample_id','h5ad_row','cell']
        metadata=metadata.sort_values(fields,kind='stable').reset_index(drop=True)
        counts=_read_selected_h5ad_rows(path,cfg['input']['counts_layer'],metadata['h5ad_row'],len(gene_names))
        totals=np.asarray(counts.sum(axis=0)).ravel().astype(float)
        detected=np.asarray((counts>0).sum(axis=0)).ravel()/counts.shape[0]
        variance=_sparse_log_variance(counts)
        selected=np.flatnonzero((totals>=float(de['min_gene_total_counts'])) &
                                (detected>=float(de['min_gene_detection_fraction'])) & np.isfinite(variance))
        counts=counts[:,selected].tocsr().astype(np.float32)
        names=gene_names[selected]
        genes=pd.DataFrame({'gene':names,'gene_upper':np.char.upper(names.astype(str))})
    metadata.to_csv(work/'cells.csv.gz',index=False,compression='gzip')
    genes.to_csv(work/'genes.csv',index=False)
    return counts,metadata,genes


def cpm_rows(matrix, config):
    if config['cpm_precision']=='float32':
        array=matrix.toarray().astype(np.float32)
        library=array.sum(axis=1,dtype=np.float64)
        scale=(float(config['normalization_target'])/library).astype(np.float32)
        return array*scale[:,None]
    array=matrix.toarray().astype(np.float64)
    library=array.sum(axis=1)
    return array*(float(config['normalization_target'])/library)[:,None]


def run_differential(cfg, input_path, mapping, output, root):
    output.mkdir(parents=True,exist_ok=True)
    work=output/'_work'
    work.mkdir(exist_ok=True)
    de=dict(cfg['differential'])
    for field in ['go_obo_path','gaf_path']:
        de[field]=str(root/de[field]) if not Path(de[field]).is_absolute() else de[field]
    counts,metadata,genes=prepare_counts(cfg,input_path,mapping,work,root)
    log(f"Differential input: {counts.shape[0]:,} hepatocytes x {counts.shape[1]:,} genes")
    effects=[]
    for condition in de['target_conditions']:
        control=str(de['control_by_target'][str(condition)])
        positions=np.flatnonzero(metadata['treatment'].isin([control,str(condition)]).to_numpy())
        pair_metadata=metadata.iloc[positions].reset_index(drop=True)
        cpm=cpm_rows(counts[positions],de)
        local=dict(de,target_conditions=[str(condition)])
        log(f"Gene effects: {condition} versus {control}")
        effects.append(compute_axis_gene_effects(local,cpm,pair_metadata,genes))
        del cpm
    axis=pd.concat(effects,ignore_index=True)
    axis.to_csv(work/'gene_effects.csv.gz',index=False,compression='gzip')
    del counts
    terms,signatures=load_go_signatures(de,genes)
    log(f"GSEA: {len(signatures):,} GO terms from complete gene rankings")
    go_parts=[]
    for condition in de['target_conditions']:
        frame=axis[axis['condition'].eq(str(condition))]
        log(f"GO effects: {condition}")
        result=run_prerank(de,frame['gene_upper'],frame['axis_consensus_did'].to_numpy(float),
                           signatures,int(de['gsea_seed_offsets'][str(condition)]))
        result.insert(0,'condition',str(condition))
        result['go_term']=result['go_id'].map(terms.set_index('go_id')['go_term'])
        go_parts.append(result)
    go=pd.concat(go_parts,ignore_index=True)
    go.to_csv(work/'go_effects.csv.gz',index=False,compression='gzip')
    gene_result=axis[['condition','gene','axis_consensus_did','axis_consensus_intersection_raw_p_value',
                      'axis_consensus_intersection_fdr']].rename(columns={'gene':'feature',
                      'axis_consensus_did':'Axis_DiD','axis_consensus_intersection_raw_p_value':'Axis_DiD_raw_p_value',
                      'axis_consensus_intersection_fdr':'Axis_DiD_fdr'})
    gene_result.insert(0,'feature_type','gene')
    gene_result['go_term']=np.nan
    term_result=go[['condition','go_id','go_term','nes','raw_p_value','fdr']].rename(columns={
        'go_id':'feature','nes':'Axis_DiD','raw_p_value':'Axis_DiD_raw_p_value','fdr':'Axis_DiD_fdr'})
    term_result.insert(0,'feature_type','GO_term')
    final=pd.concat([gene_result,term_result],ignore_index=True)
    final['Axis_DiD_raw_p_significant']=pd.to_numeric(final['Axis_DiD_raw_p_value']).lt(float(de['raw_p_threshold']))
    final=final[final['Axis_DiD_raw_p_significant']].copy()
    final=final[['feature_type','condition','feature','go_term','Axis_DiD','Axis_DiD_raw_p_value',
                 'Axis_DiD_fdr','Axis_DiD_raw_p_significant']].sort_values(['condition','feature_type','feature'],kind='stable')
    path=output/'HESMAP_gene_term_results.csv'
    final.to_csv(path,index=False)
    log(f"HESMAP results: {len(final):,} significant gene/GO records -> {path}")
    return final


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config',required=True)
    parser.add_argument('--input')
    parser.add_argument('--output')
    parser.add_argument('--mapping')
    args=parser.parse_args()
    root=Path(__file__).resolve().parent
    cfg=yaml.safe_load(Path(args.config).read_text())
    input_path=Path(args.input or cfg['input']['path'])
    output=Path(args.output or cfg['output']['path'])
    if not input_path.is_absolute():input_path=root/input_path
    if not output.is_absolute():output=root/output
    mapping=Path(args.mapping) if args.mapping else output/'cell_mapping.csv.gz'
    run_differential(cfg,input_path,mapping,output,root)
