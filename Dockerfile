FROM python:3.12-slim@sha256:5b5fe805d367f8f5a359ded6ab2652b7f9a206453ee6ee789c0045ba6ec15016

ENV PYTHONUNBUFFERED=1 PYTHONDONTWRITEBYTECODE=1
WORKDIR /app

COPY requirements.txt ./
RUN python -m pip install --no-cache-dir -r requirements.txt && python -m pip check

COPY config/pilot-products.json ./config/
COPY src/roman_pilot.py src/photometry_smoke_test.py src/progress.py src/real_photometry.py src/crowded_psf.py ./src/
COPY src/compare_photometry.py ./src/
COPY src/blend_review.py ./src/
COPY src/expanded_sample.py src/expanded_photometry.py src/expanded_followup.py ./src/
COPY src/catalog_match.py ./src/
COPY src/validate_source.py ./src/
COPY src/spatial_psf.py ./src/
COPY src/pointing_diagnostics.py ./src/
COPY src/holdout_sample.py ./src/
COPY src/holdout_photometry.py ./src/
COPY src/blend_diagnostics.py ./src/
COPY src/patch_comparison.py ./src/
COPY src/m13_sample.py ./src/
COPY src/m13_comparison.py ./src/
COPY src/m13_focus.py ./src/
COPY src/m13_sparse_patch.py ./src/
COPY src/m13_local_psf.py ./src/
COPY src/m13_variables.py ./src/
COPY src/m13_known_variables.py ./src/
COPY src/m13_period_recovery.py ./src/
COPY src/m13_transit_injection.py ./src/
COPY src/m13_cadence_probe.py ./src/
COPY src/lmc_transit_readiness.py ./src/
COPY src/roman_dense_cutouts.py ./src/
COPY src/roman_dense_photometry.py ./src/
COPY src/tess_transit_control.py ./src/
COPY src/tess_blind_benchmark.py ./src/
COPY src/tess_native_transits.py ./src/
COPY src/tess_alert_vetting.py ./src/
COPY src/tess_disposition.py ./src/
COPY src/tess_candidate_search.py ./src/
COPY src/transit_cadence_budget.py ./src/
COPY src/roman_repeated_transits.py ./src/
COPY src/roman_visit_precision.py ./src/
COPY src/roman_precision_followup.py ./src/
COPY src/roman_precision_visit_audit.py ./src/
ENTRYPOINT ["python", "/app/src/roman_pilot.py"]
