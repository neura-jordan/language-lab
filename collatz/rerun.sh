#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c MANIFEST.sha256 --quiet
export PYTHONDONTWRITEBYTECODE=1
cd review
test ! -e work
mkdir comparison_reference
mv first.log bit?.log bit?.time saved.log matched.log plan.log readback.log comparison_reference/
bash first.sh
bash rest.sh
python3 check_codec.py --files >readback.log
python3 audit.py | diff -u reconciled.log -
diff -u comparison_reference/readback.log readback.log
for name in saved matched;do
 diff -u <(head -n -1 "comparison_reference/$name.log") <(head -n -1 "$name.log")
done
echo 'Full comparison and independent sample readback passed.'
