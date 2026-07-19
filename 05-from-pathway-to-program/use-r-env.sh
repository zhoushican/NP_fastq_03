#!/usr/bin/env bash
set -euo pipefail

r_env="${1:-default}"

case "${r_env}" in
    default|decoupler)
        ;;
    *)
        echo "Unknown R environment: ${r_env}" >&2
        echo "Usage: bash use-r-env.sh [default|decoupler]" >&2
        exit 1
        ;;
esac

mkdir -p .vscode

cat > .vscode/settings.json <<EOF
{
    "r.rpath.linux": "\${workspaceFolder}/.pixi/envs/${r_env}/bin/R",
    "r.rterm.linux": "\${workspaceFolder}/.pixi/envs/${r_env}/bin/R"
}
EOF
