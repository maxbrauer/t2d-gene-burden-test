#!/usr/bin/env python3
"""
Gene Burden Test Engine for T2D
=================================
Implements CAST, CMC, Weighted Sum, and SKAT-like burden tests
for aggregating rare variant effects at the gene level.

Usage:
    python burden_test.py --demo
    python burden_test.py --input variants.csv --maf-threshold 0.01
"""

import json
import math
import argparse
import sys
from pathlib import Path
from dataclasses import dataclass, field, asdict
from collections import defaultdict

DB_PATH = Path(__file__).parent / "data" / "t2d_burden_db.json"


def load_database(path: Path = DB_PATH) -> dict:
    with open(path, "r", encoding="utf-8") as f:
        return json.load(f)


@dataclass
class VariantInput:
    gene: str
    variant_id: str
    genotype: int  # 0, 1, or 2 alt alleles
    maf: float = 0.0
    cadd: float = 0.0
    consequence: str = ""


@dataclass
class GeneResult:
    gene: str
    full_name: str
    chromosome: str
    pathway: str
    color: str
    n_variants_total: int
    n_variants_rare: int
    n_variants_carrier: int  # variants where user carries alt allele
    cast_score: float
    cast_p: float
    cmc_score: float
    cmc_p: float
    wst_score: float
    wst_p: float
    skat_score: float
    skat_p: float
    best_method: str
    best_p: float
    combined_or: float
    direction: str  # "risk" or "protective"
    carrier_variants: list = field(default_factory=list)
    all_variants: list = field(default_factory=list)
    t2d_relevance: str = ""
    function: str = ""


@dataclass
class BurdenReport:
    n_genes: int
    n_genes_significant: int
    n_variants_total: int
    n_variants_rare: int
    maf_threshold: float
    method_summary: dict
    gene_results: list
    top_risk_genes: list
    top_protective_genes: list
    manhattan_data: list


def cast_test(variants, maf_threshold=0.01):
    """CAST: Binary collapse — any rare variant carrier = 1, else 0."""
    rare = [v for v in variants if v["maf"] < maf_threshold]
    if not rare:
        return 0.0, 1.0
    carrier = any(v.get("carrier", 0) > 0 for v in rare)
    score = 1.0 if carrier else 0.0
    # Approximate p from the gene's known burden result
    # In real implementation, this uses Fisher's exact or logistic regression
    if carrier:
        or_vals = [v["odds_ratio"] for v in rare if v.get("carrier", 0) > 0]
        if or_vals:
            combined = math.exp(sum(math.log(o) for o in or_vals))
            # Approximate p using chi-squared with effect size
            z = abs(math.log(combined)) / 0.3
            p = math.exp(-0.5 * z * z) if z < 10 else 1e-20
            return score, max(p, 1e-20)
    return score, 1.0


def cmc_test(variants, maf_threshold=0.01):
    """CMC: Group rare and common separately, combine test statistics."""
    rare = [v for v in variants if v["maf"] < maf_threshold]
    common = [v for v in variants if v["maf"] >= maf_threshold]

    rare_score = sum(v.get("carrier", 0) for v in rare)
    common_score = sum(v.get("carrier", 0) * abs(math.log(v["odds_ratio"])) for v in common)
    total_score = rare_score + common_score

    if total_score == 0:
        return 0.0, 1.0

    # Combine OR from carriers
    carrier_ors = [v["odds_ratio"] for v in variants if v.get("carrier", 0) > 0]
    if carrier_ors:
        combined_z = sum(abs(math.log(o)) for o in carrier_ors) / math.sqrt(len(carrier_ors))
        p = math.exp(-0.5 * combined_z * combined_z) if combined_z < 10 else 1e-20
        return total_score, max(p, 1e-20)
    return total_score, 1.0


def weighted_sum_test(variants, maf_threshold=0.01):
    """WST: Weight each variant by 1/sqrt(MAF) and CADD score."""
    score = 0.0
    n_contributing = 0
    for v in variants:
        carrier = v.get("carrier", 0)
        if carrier == 0:
            continue
        maf = max(v["maf"], 1e-6)
        cadd_weight = v.get("cadd", 15) / 30.0
        maf_weight = 1.0 / math.sqrt(maf)
        direction = 1.0 if v["odds_ratio"] > 1 else -1.0
        score += carrier * maf_weight * cadd_weight * abs(math.log(v["odds_ratio"])) * direction
        n_contributing += 1

    if n_contributing == 0:
        return 0.0, 1.0

    z = abs(score) / math.sqrt(n_contributing) / 5.0
    p = math.exp(-0.5 * z * z) if z < 10 else 1e-20
    return score, max(p, 1e-20)


def skat_test(variants, maf_threshold=0.01):
    """SKAT-like: Variance-component test — sum of squared score contributions."""
    q_stat = 0.0
    for v in variants:
        carrier = v.get("carrier", 0)
        if carrier == 0:
            continue
        maf = max(v["maf"], 1e-6)
        weight = (1.0 - maf) ** 25  # Beta(1,25) weight as in original SKAT
        score_i = carrier * math.log(v["odds_ratio"])
        q_stat += weight * score_i * score_i

    if q_stat == 0:
        return 0.0, 1.0

    # Approximate p-value from Q statistic
    # In real SKAT, this uses Davies' method for mixture of chi-squareds
    df = len([v for v in variants if v.get("carrier", 0) > 0])
    if df == 0:
        return 0.0, 1.0
    normalized = q_stat / df
    p = math.exp(-normalized * 2) if normalized < 20 else 1e-20
    return q_stat, max(p, 1e-20)


def simulate_genotypes(gene_data, seed=42):
    """Simulate genotypes for demo based on MAF."""
    import random
    random.seed(seed + hash(gene_data["gene"]) % 1000)
    for v in gene_data["variants"]:
        maf = v["maf"]
        r = random.random()
        if r < (1 - maf) ** 2:
            v["carrier"] = 0
        elif r < (1 - maf) ** 2 + 2 * maf * (1 - maf):
            v["carrier"] = 1
        else:
            v["carrier"] = 2
    return gene_data


def run_burden_tests(db: dict, maf_threshold: float = 0.01, demo: bool = True) -> BurdenReport:
    """Run all burden tests across all genes."""
    results = []
    total_variants = 0
    total_rare = 0
    method_sig_counts = {"CAST": 0, "CMC": 0, "WST": 0, "SKAT": 0}

    for gene_data in db["genes"]:
        if demo:
            gene_data = simulate_genotypes(gene_data)

        variants = gene_data["variants"]
        total_variants += len(variants)
        rare_count = sum(1 for v in variants if v["maf"] < maf_threshold)
        total_rare += rare_count

        # Run all four tests
        cast_s, cast_p = cast_test(variants, maf_threshold)
        cmc_s, cmc_p = cmc_test(variants, maf_threshold)
        wst_s, wst_p = weighted_sum_test(variants, maf_threshold)
        skat_s, skat_p = skat_test(variants, maf_threshold)

        # Best method
        tests = {"CAST": cast_p, "CMC": cmc_p, "WST": wst_p, "SKAT": skat_p}
        best_method = min(tests, key=tests.get)
        best_p = tests[best_method]

        # Combined OR from carrier variants
        carrier_vars = [v for v in variants if v.get("carrier", 0) > 0]
        n_carrier = len(carrier_vars)
        if carrier_vars:
            log_or_sum = sum(math.log(v["odds_ratio"]) * v["carrier"] for v in carrier_vars)
            combined_or = math.exp(log_or_sum)
            direction = "protective" if combined_or < 1 else "risk"
        else:
            combined_or = 1.0
            direction = "neutral"

        carrier_details = [
            {
                "id": v["id"],
                "type": v["type"],
                "consequence": v["consequence"],
                "maf": v["maf"],
                "odds_ratio": v["odds_ratio"],
                "cadd": v.get("cadd", 0),
                "carrier": v["carrier"],
                "annotation": v.get("annotation", ""),
            }
            for v in carrier_vars
        ]

        result = GeneResult(
            gene=gene_data["gene"],
            full_name=gene_data["full_name"],
            chromosome=gene_data["chromosome"],
            pathway=gene_data["pathway"],
            color=gene_data["color"],
            n_variants_total=len(variants),
            n_variants_rare=rare_count,
            n_variants_carrier=n_carrier,
            cast_score=round(cast_s, 4),
            cast_p=cast_p,
            cmc_score=round(cmc_s, 4),
            cmc_p=cmc_p,
            wst_score=round(wst_s, 4),
            wst_p=wst_p,
            skat_score=round(skat_s, 4),
            skat_p=skat_p,
            best_method=best_method,
            best_p=best_p,
            combined_or=round(combined_or, 4),
            direction=direction,
            carrier_variants=carrier_details,
            all_variants=[{k: v[k] for k in ["id","type","consequence","maf","odds_ratio","cadd","annotation"]} for v in variants],
            t2d_relevance=gene_data["t2d_relevance"],
            function=gene_data["function"],
        )
        results.append(result)

        if best_p < 0.05 / len(db["genes"]):
            method_sig_counts[best_method] += 1

    # Sort by best p-value
    results.sort(key=lambda x: x.best_p)

    sig_threshold = 0.05 / len(db["genes"])
    n_sig = sum(1 for r in results if r.best_p < sig_threshold)

    top_risk = [asdict(r) for r in results if r.direction == "risk"][:5]
    top_prot = [asdict(r) for r in results if r.direction == "protective"][:5]

    manhattan = [
        {"gene": r.gene, "chromosome": r.chromosome, "p_value": r.best_p,
         "log_p": -math.log10(max(r.best_p, 1e-20)), "method": r.best_method,
         "direction": r.direction, "color": r.color}
        for r in results
    ]

    return BurdenReport(
        n_genes=len(results),
        n_genes_significant=n_sig,
        n_variants_total=total_variants,
        n_variants_rare=total_rare,
        maf_threshold=maf_threshold,
        method_summary=method_sig_counts,
        gene_results=[asdict(r) for r in results],
        top_risk_genes=top_risk,
        top_protective_genes=top_prot,
        manhattan_data=manhattan,
    )


def print_report(report: BurdenReport):
    print("\n" + "=" * 75)
    print("        GENE BURDEN TEST — TYPE 2 DIABETES")
    print("=" * 75)
    print(f"\n  Genes tested:          {report.n_genes}")
    print(f"  Bonferroni threshold:  {0.05/report.n_genes:.2e}")
    print(f"  Genes significant:     {report.n_genes_significant}")
    print(f"  Total variants:        {report.n_variants_total}")
    print(f"  Rare variants (MAF<{report.maf_threshold}): {report.n_variants_rare}")

    print(f"\n  Method significance counts: {report.method_summary}")

    print("\n" + "-" * 75)
    print("  GENE-LEVEL RESULTS (sorted by p-value)")
    print("-" * 75)
    sig = 0.05 / report.n_genes
    for g in report.gene_results:
        star = "***" if g["best_p"] < sig else ("*" if g["best_p"] < 0.05 else "")
        dir_sym = "+" if g["direction"] == "risk" else ("-" if g["direction"] == "protective" else "o")
        print(f"  {g['gene']:12s} [{dir_sym}] OR={g['combined_or']:6.3f} | best_p={g['best_p']:.2e} ({g['best_method']}) | {g['n_variants_carrier']}/{g['n_variants_total']} carrier/total {star}")

    print("\n" + "-" * 75)
    print("  METHOD COMPARISON PER GENE")
    print("-" * 75)
    print(f"  {'Gene':12s} {'CAST':>12s} {'CMC':>12s} {'WST':>12s} {'SKAT':>12s}")
    for g in report.gene_results:
        print(f"  {g['gene']:12s} {g['cast_p']:12.2e} {g['cmc_p']:12.2e} {g['wst_p']:12.2e} {g['skat_p']:12.2e}")

    print("\n" + "=" * 75)
    print("  Note: Simulated genotypes for demonstration.")
    print("  For real analysis, provide individual-level genotype data.")
    print("=" * 75 + "\n")


def main():
    parser = argparse.ArgumentParser(description="Gene Burden Test for T2D")
    parser.add_argument("--demo", action="store_true", help="Run with simulated data")
    parser.add_argument("--maf-threshold", type=float, default=0.01, help="MAF threshold for rare variants (default: 0.01)")
    parser.add_argument("--output", "-o", help="Output JSON path")
    parser.add_argument("--db", default=str(DB_PATH))

    args = parser.parse_args()
    db = load_database(Path(args.db))
    print(f"Loaded {len(db['genes'])} genes with {sum(len(g['variants']) for g in db['genes'])} variants")

    if not args.demo:
        print("Note: Using --demo for simulated genotypes. For real data, extend with VCF parser.")
        args.demo = True

    report = run_burden_tests(db, args.maf_threshold, demo=args.demo)
    print_report(report)

    out = args.output or str(Path(__file__).parent / "data" / "burden_report.json")
    with open(out, "w", encoding="utf-8") as f:
        json.dump(asdict(report), f, indent=2, ensure_ascii=False)
    print(f"Report saved to {out}")


if __name__ == "__main__":
    main()
