"""Snowpack sensitivity to a warming ladder in a rain-on-snow storyline."""

from hydroturing.criteria.base import FAIL, PASS, CriterionResult, criterion, make_window
from hydroturing.protocol import RunResult
from hydroturing.spec import ProbeSpec


@criterion("rain_on_snow_response", paired=True)
def rain_on_snow_response(
    runs: dict[str, RunResult], probe: ProbeSpec, params: dict
) -> CriterionResult:
    """Check the antecedent snow response and report changes in storm delivery."""
    diagnostics = {}
    rainfall_bounds_ok = True
    tolerance = 1e-6
    for name, run in runs.items():
        window = make_window(run, probe, params["phase"])
        precipitation = float(window.volume(window.forcing["pr"]).sum())
        delivery = float(window.volume(window.table["snm"]).sum())
        diagnostics[name] = {
            "antecedent_swe_mm": float(window.state0["snw"]),
            "final_swe_mm": float(window.table["snw"].iloc[-1]),
            "precipitation_mm": precipitation,
            "snow_module_delivery_mm": delivery,
        }
        if "prra" in window.table:
            rainfall = window.volume(window.table["prra"])
            total = window.volume(window.forcing["pr"])
            rainfall_bounds_ok &= bool(
                ((rainfall >= -tolerance) & (rainfall <= total + tolerance)).all()
            )
            diagnostics[name]["liquid_precipitation_mm"] = float(rainfall.sum())

        if "mrro" in window.table:
            runoff = window.table["mrro"].to_numpy(dtype=float)
            diagnostics[name].update(
                runoff_mm=float(window.volume(runoff).sum()),
                peak_runoff_mm_per_day=float(runoff.max()),
                peak_runoff_date=str(window.forcing["time"].iloc[runoff.argmax()]),
            )

    control = diagnostics[probe.variants[0]]
    comparison_metrics = (
        "antecedent_swe_mm",
        "snow_module_delivery_mm",
        "runoff_mm",
        "liquid_precipitation_mm",
    )
    changes_from_control = {
        name: {
            metric: value[metric] - control[metric]
            for metric in comparison_metrics
            if metric in value and metric in control
        }
        for name, value in diagnostics.items()
        if name != probe.variants[0]
    }
    control_swe = control["antecedent_swe_mm"]
    warmed_swe = [diagnostics[name]["antecedent_swe_mm"] for name in probe.variants[1:]]
    swe_values = ", ".join(
        f"{name}={diagnostics[name]['antecedent_swe_mm']:.4f}" for name in probe.variants
    )
    passed = control_swe > 0.0 and all(0.0 < swe < control_swe for swe in warmed_swe)
    rainfall = [
        diagnostics[name]["liquid_precipitation_mm"]
        for name in probe.variants
        if "liquid_precipitation_mm" in diagnostics[name]
    ]
    rainfall_status = "unavailable"
    rainfall_message = "liquid precipitation check unavailable"
    if len(rainfall) == len(probe.variants):
        ordered = all(right >= left - tolerance for left, right in zip(rainfall, rainfall[1:]))
        rainfall_passed = rainfall_bounds_ok and ordered and (
            abs(rainfall[0] - control["precipitation_mm"]) <= tolerance
            or rainfall[-1] > rainfall[0] + tolerance
        )
        passed &= rainfall_passed
        rainfall_status = PASS if rainfall_passed else FAIL
        rain_values = ", ".join(f"{value:.1f}" for value in rainfall)
        rainfall_message = (
            f"liquid precipitation by warming level [{rain_values}] mm "
            f"({rainfall_status})"
        )
    return CriterionResult(
        name="rain_on_snow_response",
        status=PASS if passed else FAIL,
        value=max(warmed_swe) / control_swe if control_swe > 0.0 else None,
        threshold=1.0,
        message=(
            f"prestorm SWE [{swe_values}] mm (each warmed run must be above zero "
            f"and below control). {rainfall_message}"
        ),
        diagnostics={
            "variants": diagnostics,
            "changes_from_control": changes_from_control,
            "liquid_precipitation_check": rainfall_status,
        },
    )
