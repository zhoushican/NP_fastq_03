#!/usr/bin/env bash
set -euo pipefail

mkdir -p .vscode

bash use-r-env.sh default

# Register cNMF Jupyter kernel (ipykernel lives in the cnmf env, not default)
pixi run -e cnmf python -m ipykernel install --user \
  --name=05-gene-program-cnmf \
  --display-name="cnmf (05-gene-program)"

cat > .vscode/settings.json <<'EOF'
{
    "r.rpath.linux": "${workspaceFolder}/.pixi/envs/default/bin/R",
    "r.rterm.linux": "${workspaceFolder}/.pixi/envs/default/bin/R",
    "python.defaultInterpreterPath": "${workspaceFolder}/.pixi/envs/cnmf/bin/python",
    "jupyter.kernels.excludePythonEnvironments": [
        "${workspaceFolder}/.pixi/envs/default/bin/python"
    ],
    "notebook.defaultFormatter": "ms-python.python"
}
EOF
