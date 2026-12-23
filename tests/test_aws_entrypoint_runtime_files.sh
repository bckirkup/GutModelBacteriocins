#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
ENTRYPOINT="${ROOT}/deploy/aws/entry.sh"
DOCKERFILE="${ROOT}/deploy/aws/Dockerfile"

mapfile -t sourced_files < <(
  sed -nE 's/^[[:space:]]*source[[:space:]]+"\$\{SCRIPT_DIR\}\/([^"]+)".*/\1/p' \
    "${ENTRYPOINT}"
)
mapfile -t python_files < <(
  sed -nE 's/^[[:space:]]*python3[[:space:]]+"\$\{SCRIPT_DIR\}\/([^"]+)".*/\1/p' \
    "${ENTRYPOINT}"
)
mapfile -t runtime_files < <(printf '%s\n' "${sourced_files[@]}" "${python_files[@]}" | sort -u)

if [[ "${#runtime_files[@]}" -eq 0 ]]; then
  echo "No SCRIPT_DIR runtime files found in entrypoint" >&2
  exit 1
fi

for file in "${runtime_files[@]}"; do
  source_path="${ROOT}/deploy/aws/${file}"
  destination="/opt/gutibm/${file}"

  [[ -f "${source_path}" ]] || {
    echo "Missing entrypoint source file: ${source_path}" >&2
    exit 1
  }
  copy_line="$(grep -E \
    "COPY .*deploy/aws/${file}[[:space:]]+${destination}([[:space:]]|$)" \
    "${DOCKERFILE}" || true)"
  [[ -n "${copy_line}" ]] || {
    echo "Dockerfile does not install sourced file: ${file}" >&2
    exit 1
  }
  grep -Fq -- "--chown=root:root" <<<"${copy_line}" \
    || {
    echo "Dockerfile does not preserve root ownership for sourced file: ${file}" >&2
    exit 1
  }
  grep -Fq -- "--chmod=755" <<<"${copy_line}" || {
    echo "Dockerfile does not preserve executable permissions for sourced file: ${file}" >&2
    exit 1
  }
  sed_line="$(awk '/sed -i/{capture=1} capture{print; if ($0 !~ /\\$/) exit}' "${DOCKERFILE}" || true)"
  grep -Fq "${destination}" <<<"${sed_line}" || {
    echo "Dockerfile does not normalize sourced file line endings: ${file}" >&2
    exit 1
  }
done

grep -Eq 'COPY .*python/gut_ibm_tools/path_utils\.py[[:space:]]+/opt/gutibm/gut_ibm_tools/path_utils\.py([[:space:]]|$)' \
  "${DOCKERFILE}" || {
  echo "Dockerfile does not install gut_ibm_tools.path_utils runtime dependency" >&2
  exit 1
}

echo "AWS entrypoint runtime source packaging invariant passed."
