#!/usr/bin/env bash
# Launch the clone-study screens detached, per Task 3 Step 7 of
# docs/plans/2026-10-14-clone-comparative.md.
#
#   bash pipeline/clones/launch_screens.sh
#
# AMRFinder gets 9 of the 12 cores (3 workers x 3 threads); the three fast
# screens share the other 3 and run as a chain so they never contend.
# Each PID is recorded in logs/<name>.pid -- wait on it with
#   while kill -0 $(cat logs/clones_amrfinder.pid); do sleep 60; done
# and NEVER with pgrep -f, whose pattern would match the waiting shell itself.
set -u
cd "$(dirname "$0")/../.."
mkdir -p logs

nohup python3 -m pipeline.clones.run_screens --tool amrfinder --workers 3 --threads 3 \
  > logs/clones_amrfinder.log 2>&1 &
echo $! > logs/clones_amrfinder.pid

nohup bash -c 'python3 -m pipeline.clones.run_screens --tool vfdb --workers 3 --threads 1 \
  && python3 -m pipeline.clones.run_screens --tool plasmidfinder --workers 3 --threads 1 \
  && python3 -m pipeline.clones.run_screens --tool integronfinder --workers 3 --threads 1' \
  > logs/clones_screens_chain.log 2>&1 &
echo $! > logs/clones_screens_chain.pid

echo "amrfinder pid $(cat logs/clones_amrfinder.pid)"
echo "chain     pid $(cat logs/clones_screens_chain.pid)"
