FROM quay.io/jupyter/r-notebook@sha256:5f0bac06b517eba722a4775db7a35ff394bbfe11e62d445802a18e942f2c8bcc

RUN pip install --no-cache-dir papermill

COPY notebooks/notebooks_OR_Calculations_papermill.ipynb /opt/cerfac/notebook_or_calculations.ipynb
