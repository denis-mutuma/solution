FROM mambaorg/micromamba:1.5.10

WORKDIR /app
USER root

RUN micromamba install -y -n base -c conda-forge python=3.12 rdkit numpy && micromamba clean --all --yes

RUN mkdir -p /root/data /root/results

COPY solver.py /app/solver.py
COPY targets.json /root/data/targets.json

CMD ["python", "/app/solver.py"]
