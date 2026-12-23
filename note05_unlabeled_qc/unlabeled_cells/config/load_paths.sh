# Source from a shell script: . "<repo>/config/load_paths.sh"
# Exports each key of config/paths.env that is not already set in the environment.
_pp_file="$(dirname "${BASH_SOURCE[0]}")/paths.env"
while IFS='=' read -r _pp_k _pp_v; do
  case "$_pp_k" in ''|'#'*) continue ;; esac
  if [ -z "${!_pp_k+x}" ]; then export "$_pp_k=$_pp_v"; fi
done < "$_pp_file"
unset _pp_file _pp_k _pp_v
