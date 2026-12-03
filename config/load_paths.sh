# Source from bash: exports each key in config/paths.env unless already set, and REPO_ROOT.
_bph_cfg_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export REPO_ROOT="${REPO_ROOT:-$(dirname "$_bph_cfg_dir")}"
while IFS='=' read -r _k _v; do
  case "$_k" in ''|\#*) continue ;; esac
  if [ -z "${!_k+x}" ]; then export "$_k=$_v"; fi
done < "$_bph_cfg_dir/paths.env"
unset _k _v _bph_cfg_dir
