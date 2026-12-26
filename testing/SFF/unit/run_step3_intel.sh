#!/bin/bash
# Step 3 tests with the Intel toolchain (Git Bash on Windows); see run_step3_gnu.sh.
#   run_step3_intel.sh <buildroot> <ModEM-global1d dir>
TC=intel exec bash "$(dirname "$0")/run_step3_gnu.sh" "$@"
