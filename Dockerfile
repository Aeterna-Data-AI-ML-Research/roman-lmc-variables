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
ENTRYPOINT ["python", "/app/src/roman_pilot.py"]
