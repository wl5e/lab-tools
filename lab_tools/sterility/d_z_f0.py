"""D-value and Z-value calculator for sterilization validation.

Compute thermal death kinetics parameters (D-value and Z-value) from
survival-curve data, with linear regression, standard errors and confidence
intervals.

Author: Collins Amatu Gorgerat
License: MIT
"""

import argparse
import csv
import json
import math
import statistics
import sys
from typing import List, Optional, Tuple

from scipy import stats as scipy_stats


def linear_regression(
    x: List[float], y: List[float]
) -> Tuple[float, float, float, float, float, float]:
    """Perform simple linear regression of y on x.

    Returns slope, intercept, r_squared, stderr_slope, stderr_intercept,
    resid_std_err. Raises ValueError if fewer than 2 points or x has zero
    variance.
    """
    n = len(x)
    if n < 2:
        raise ValueError("At least two data points required for regression.")

    mean_x = statistics.mean(x)
    mean_y = statistics.mean(y)

    ssxx = sum((xi - mean_x) ** 2 for xi in x)
    if ssxx == 0:
        raise ValueError("x values must have variance for regression.")

    ssxy = sum((xi - mean_x) * (yi - mean_y) for xi, yi in zip(x, y))
    slope = ssxy / ssxx
    intercept = mean_y - slope * mean_x

    # residuals
    residuals = [yi - (intercept + slope * xi) for xi, yi in zip(x, y)]
    ss_res = sum(r ** 2 for r in residuals)
    ss_tot = sum((yi - mean_y) ** 2 for yi in y)
    r_squared = 1 - (ss_res / ss_tot) if ss_tot != 0 else 1.0

    # standard errors (require at least 3 points)
    dof = n - 2
    if dof < 1:
        return slope, intercept, r_squared, None, None, None
    sigma2 = ss_res / dof
    se_slope = math.sqrt(sigma2 / ssxx)
    se_intercept = math.sqrt(sigma2 * (1 / n + mean_x ** 2 / ssxx))

    return slope, intercept, r_squared, se_slope, se_intercept, math.sqrt(sigma2)


def compute_d_value(times: List[float], logN: List[float], confidence: float = 0.95) -> dict:
    """Calculate D-value from survival curve data (time in minutes, log10(N)).

    D-value = -1 / slope.
    """
    if len(times) < 2:
        raise ValueError("Need at least two time points to compute D-value.")
    if len(times) != len(logN):
        raise ValueError("times and logN must have same length.")

    slope, intercept, r_sq, se_slope, se_intercept, _ = linear_regression(times, logN)

    if slope >= 0:
        raise ValueError(
            f"Slope is non-negative ({slope:.4f}). Data does not show a death curve; cannot compute D-value."
        )

    D = -1.0 / slope

    se_D = (1.0 / (slope ** 2)) * se_slope if se_slope is not None else None

    dof = len(times) - 2
    t_crit = scipy_stats.t.ppf(1 - (1 - confidence) / 2, dof) if dof >= 1 else None
    if se_D is not None and t_crit is not None:
        lower = D - t_crit * se_D
        upper = D + t_crit * se_D
        ci = (max(0.0, lower), max(0.0, upper))
    else:
        ci = (None, None)

    result = {
        "D_value_min": D,
        "slope": slope,
        "intercept": intercept,
        "r_squared": r_sq,
        "se_D": se_D,
        "confidence_interval_95": ci,
        "unit": "minutes",
    }
    return result


def compute_z_value(
    temperatures: List[float], d_values: List[float], confidence: float = 0.95
) -> dict:
    """Calculate Z-value from D-values at different temperatures.

    Model: log10(D) = a - (1/Z)*T  => Z = -1 / slope.
    """
    if len(temperatures) < 2:
        raise ValueError("Need at least two temperature-Dvalue pairs to compute Z-value.")
    if len(temperatures) != len(d_values):
        raise ValueError("temperatures and d_values must have same length.")

    logD = [math.log10(d) for d in d_values]
    slope, intercept, r_sq, se_slope, se_intercept, _ = linear_regression(temperatures, logD)

    if slope >= 0:
        raise ValueError(
            f"Slope of logD vs T is non-negative ({slope:.4f}). D-value should decrease with temperature; check data."
        )

    Z = -1.0 / slope

    se_Z = (1.0 / (slope ** 2)) * se_slope if se_slope is not None else None

    dof = len(temperatures) - 2
    t_crit = scipy_stats.t.ppf(1 - (1 - confidence) / 2, dof) if dof >= 1 else None
    if se_Z is not None and t_crit is not None:
        lower = Z - t_crit * se_Z
        upper = Z + t_crit * se_Z
        ci = (max(0.0, lower), max(0.0, upper))
    else:
        ci = (None, None)

    result = {
        "Z_value_C": Z,
        "slope": slope,
        "intercept": intercept,
        "r_squared": r_sq,
        "se_Z": se_Z,
        "confidence_interval_95": ci,
        "unit": "°C",
    }
    return result


def compute_f0(
    profile: List[Tuple[float, float]],
    z: float = 10.0,
    reference_temperature: float = 121.1,
) -> float:
    """Compute F0 as the reference-temperature equivalent time.

    ``profile`` is a sequence of ``(temperature_C, time_min)`` steps. F0 is
    the sum of ``time_min * 10 ** ((temperature_C - 121.1) / z)`` over all
    steps.
    """
    if z <= 0:
        raise ValueError("z must be positive.")
    total = 0.0
    for temperature, time_min in profile:
        if time_min < 0:
            raise ValueError("durations must be non-negative.")
        total += time_min * (10.0 ** ((temperature - reference_temperature) / z))
    return total


def compute_f0_sal(
    bioburden: float,
    d121: float,
    sal: float = 1e-6,
) -> float:
    """Compute the F0 required to reach a target sterility assurance level.

    Uses the formula ``F0 = D121 * (log10(N0) - log10(SAL))`` where ``N0`` is
    the initial bioburden and ``SAL`` is the target probability of a
    non-sterile unit.
    """
    if bioburden <= 0:
        raise ValueError("bioburden must be positive.")
    if d121 <= 0:
        raise ValueError("d121 must be positive.")
    if not 0 < sal < 1:
        raise ValueError("sal must be between 0 and 1.")
    return d121 * (math.log10(bioburden) - math.log10(sal))


def read_csv(filename: str) -> List[dict]:
    """Read CSV with columns: temperature (optional), time, logN."""
    rows = []
    with open(filename, newline="") as f:
        reader = csv.DictReader(f)
        for row in reader:
            rows.append(row)
    return rows


def parse_profile_rows(rows: List[dict]) -> List[Tuple[float, float]]:
    """Parse rows with columns ``time`` and ``temperature`` for F0.

    Returns a list of ``(temperature_C, time_min)`` steps suitable for
    :func:`compute_f0`. Raises ``ValueError`` with the row number for
    malformed rows.
    """
    profile: List[Tuple[float, float]] = []
    for i, row in enumerate(rows, start=1):
        try:
            time_raw = row["time"]
            temp_raw = row["temperature"]
        except KeyError as exc:
            missing = exc.args[0]
            raise ValueError(
                f"Row {i}: missing column {missing!r}; expected 'time' and 'temperature'."
            )
        try:
            time_min = float(time_raw)
            temp_c = float(temp_raw)
        except (TypeError, ValueError):
            raise ValueError(
                f"Row {i}: time and temperature must be numeric "
                f"(got {time_raw!r}, {temp_raw!r})."
            )
        if time_min < 0:
            raise ValueError(f"Row {i}: time must be non-negative (got {time_min}).")
        profile.append((temp_c, time_min))
    if not profile:
        raise ValueError("No data rows found in F0 profile.")
    return profile


def parse_data(rows: List[dict], require_temp: bool = False) -> Tuple[List[float], List[float], List[float]]:
    """Extract lists of times, logN, and optionally temperatures.

    Returns temps, times, logN. temps may be empty if not present.
    """
    times = []
    logN = []
    temps = []
    for i, row in enumerate(rows, start=1):
        try:
            t = float(row["time"])
            n = float(row["logN"])
            times.append(t)
            logN.append(n)
        except (KeyError, ValueError) as e:
            raise ValueError(f"Row {i}: invalid time or logN: {e}")
        if "temperature" in row and row["temperature"].strip() != "":
            try:
                temp_val = float(row["temperature"])
                temps.append(temp_val)
            except ValueError:
                raise ValueError(f"Row {i}: invalid temperature value.")
        elif require_temp:
            raise ValueError(f"Row {i}: missing temperature, required for Z-value calculation.")
    if require_temp and len(temps) != len(times):
        raise ValueError("Temperature column must have same number of entries as data rows.")

    return temps, times, logN


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="D-value and Z-value calculator for sterilization validation"
    )
    subparsers = parser.add_subparsers(dest="command", help="Subcommand: dvalue or zvalue")
    subparsers.required = True

    d_parser = subparsers.add_parser("dvalue", help="Compute D-value from time-logN data")
    d_parser.add_argument("input", help="CSV file with columns: time, logN")
    d_parser.add_argument(
        "--confidence", type=float, default=0.95,
        help="Confidence level for interval (default 0.95)",
    )
    d_parser.add_argument(
        "--json", action="store_true",
        help="Output results as JSON",
    )

    z_parser = subparsers.add_parser(
        "zvalue",
        help="Compute Z-value from multiple temperature-D-value pairs",
    )
    z_parser.add_argument(
        "input",
        help="CSV file with columns: temperature, time, logN (multiple runs at different temperatures); "
        "the tool will compute D-value per temperature then Z-value.",
    )
    z_parser.add_argument(
        "--confidence", type=float, default=0.95,
        help="Confidence level (default 0.95)",
    )
    z_parser.add_argument(
        "--dvalue-only", action="store_true",
        help="Only output per-temperature D-values (no Z-value)",
    )
    z_parser.add_argument(
        "--json", action="store_true",
        help="Output results as JSON",
    )

    f_parser = subparsers.add_parser(
        "f0", help="Compute F0 from a time-temperature profile CSV"
    )
    f_parser.add_argument(
        "--input", required=True,
        help="CSV file with columns: time, temperature",
    )
    f_parser.add_argument(
        "--z", type=float, default=10.0,
        help="Z-value in °C (default 10.0)",
    )
    f_parser.add_argument(
        "--reference-temperature", type=float, default=121.1,
        help="Reference temperature in °C (default 121.1)",
    )
    f_parser.add_argument(
        "--json", action="store_true",
        help="Output results as JSON",
    )

    sal_parser = subparsers.add_parser(
        "sal", help="Compute F0 required to reach a target SAL"
    )
    sal_parser.add_argument(
        "--bioburden", type=float, required=True,
        help="Initial bioburden (CFU) in the item",
    )
    sal_parser.add_argument(
        "--d121", type=float, required=True,
        help="D-value at 121 °C in minutes",
    )
    sal_parser.add_argument(
        "--sal", type=float, default=1e-6,
        help="Target sterility assurance level (default 1e-6)",
    )
    sal_parser.add_argument(
        "--json", action="store_true",
        help="Output results as JSON",
    )

    return parser


def main(argv: Optional[List[str]] = None) -> int:
    parser = _build_parser()
    args = parser.parse_args(argv)

    if args.command == "sal":
        try:
            f0_required = compute_f0_sal(args.bioburden, args.d121, args.sal)
        except ValueError as e:
            print(f"Error: {e}", file=sys.stderr)
            return 1
        if args.json:
            print(json.dumps({
                "F0_required": f0_required,
                "bioburden": args.bioburden,
                "d121": args.d121,
                "sal": args.sal,
            }))
            return 0
        print("F0 for Target SAL")
        print("=================")
        print(f"Bioburden: {args.bioburden:g} CFU")
        print(f"D121: {args.d121:g} minutes")
        print(f"Target SAL: {args.sal:g}")
        print(f"Required F0: {f0_required:.3f} minutes")
        return 0

    try:
        rows = read_csv(args.input)
    except FileNotFoundError:
        print(f"Error: File not found: {args.input}", file=sys.stderr)
        return 1
    except Exception as e:
        print(f"Error reading CSV: {e}", file=sys.stderr)
        return 1

    if args.command == "dvalue":
        try:
            temps, times, logN = parse_data(rows, require_temp=False)
            result = compute_d_value(times, logN, args.confidence)
            if args.json:
                print(json.dumps({
                    "D_value": result["D_value_min"],
                    "D_value_ci": list(result["confidence_interval_95"]),
                    "confidence": args.confidence,
                    "slope": result["slope"],
                    "intercept": result["intercept"],
                    "r_squared": result["r_squared"],
                    "se_D": result["se_D"],
                    "unit": result["unit"],
                }))
                return 0
            print("D-value Calculation Results")
            print("============================")
            print(f"D-value: {result['D_value_min']:.3f} minutes")
            print(f"Slope: {result['slope']:.6f} log10/min")
            print(f"Intercept: {result['intercept']:.4f}")
            print(f"R²: {result['r_squared']:.6f}")
            if result["se_D"] is not None:
                print(f"Standard Error of D-value: {result['se_D']:.4f} min")
                ci_low, ci_high = result["confidence_interval_95"]
                print(f"95% Confidence Interval: [{ci_low:.4f}, {ci_high:.4f}] minutes")
        except ValueError as e:
            print(f"Error: {e}", file=sys.stderr)
            return 1

    elif args.command == "zvalue":
        try:
            temps, times, logN = parse_data(rows, require_temp=True)
            temp_to_data = {}
            for ti, ni, tempi in zip(times, logN, temps):
                temp_to_data.setdefault(tempi, []).append((ti, ni))

            d_results = {}
            for temp, data_list in sorted(temp_to_data.items()):
                if len(data_list) < 2:
                    print(
                        f"Warning: Temperature {temp} has fewer than 2 time points, "
                        "skipping D-value calculation.",
                        file=sys.stderr,
                    )
                    continue
                t_vals = [d[0] for d in data_list]
                n_vals = [d[1] for d in data_list]
                try:
                    d_val = compute_d_value(t_vals, n_vals, args.confidence)
                    d_results[temp] = d_val
                except ValueError as e:
                    print(f"Warning: Temperature {temp}: {e}", file=sys.stderr)

            if not d_results:
                print("Error: No valid D-values could be computed.", file=sys.stderr)
                return 1

            if args.json:
                per_temp = {}
                for temp in sorted(d_results):
                    d = d_results[temp]
                    per_temp[str(temp)] = {
                        "D_value": d["D_value_min"],
                        "D_value_ci": list(d["confidence_interval_95"]),
                        "r_squared": d["r_squared"],
                    }
                json_out = {"per_temperature_D": per_temp}
                if not args.dvalue_only:
                    ts = sorted(d_results.keys())
                    ds = [d_results[t]["D_value_min"] for t in ts]
                    if len(ts) >= 2:
                        try:
                            zr = compute_z_value(ts, ds, args.confidence)
                            json_out["Z_value"] = zr["Z_value_C"]
                            json_out["Z_value_ci"] = list(zr["confidence_interval_95"])
                        except ValueError:
                            pass
                print(json.dumps(json_out))
                return 0

            print("Per-temperature D-values")
            print("--------------------------")
            for temp in sorted(d_results):
                d = d_results[temp]
                D_val = d["D_value_min"]
                print(f"Temperature {temp}°C: D = {D_val:.3f} min (R²={d['r_squared']:.4f})")

            if args.dvalue_only:
                return 0

            temps_list = sorted(d_results.keys())
            d_vals_list = [d_results[t]["D_value_min"] for t in temps_list]
            if len(temps_list) < 2:
                print(
                    "Error: Need at least two temperatures with valid D-values to compute Z-value.",
                    file=sys.stderr,
                )
                return 1

            print("\nZ-value Calculation")
            print("-------------------")
            try:
                z_result = compute_z_value(temps_list, d_vals_list, args.confidence)
                print(f"Z-value: {z_result['Z_value_C']:.2f} °C")
                print(f"Slope of log10(D) vs T: {z_result['slope']:.6f}")
                print(f"R²: {z_result['r_squared']:.4f}")
                if z_result["se_Z"] is not None:
                    ci_low, ci_high = z_result["confidence_interval_95"]
                    print(f"95% CI: [{ci_low:.2f}, {ci_high:.2f}] °C")
            except ValueError as e:
                print(f"Error computing Z-value: {e}", file=sys.stderr)
                return 1

        except ValueError as e:
            print(f"Error: {e}", file=sys.stderr)
            return 1

    elif args.command == "f0":
        try:
            profile = parse_profile_rows(rows)
            f0 = compute_f0(
                profile, z=args.z, reference_temperature=args.reference_temperature
            )
            if args.json:
                print(json.dumps({
                    "F0": f0,
                    "z": args.z,
                    "reference_temperature": args.reference_temperature,
                }))
                return 0
            print("F0 Calculation Results")
            print("======================")
            print(f"F0: {f0:.3f} minutes")
            print(f"Z-value: {args.z} °C")
            print(f"Reference temperature: {args.reference_temperature} °C")
            print(f"Profile steps: {len(profile)}")
        except ValueError as e:
            print(f"Error: {e}", file=sys.stderr)
            return 1

    return 0


if __name__ == "__main__":
    sys.exit(main())
