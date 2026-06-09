

LOGFILE="output.log"
o2-analysis-cf-femto-triplet-track-track-cascade -b --configuration json://configuration.json --aod-file @/home/feriorob/PhD_analysis/task/PPXi/input_list_test.txt --aod-writer-json OutputDirector.json > $LOGFILE  |

rc=$?

if [ "$rc" -eq 0 ]; then
    echo "Workflow finished successfully"
else
    echo "Error: Workflow failed with status $rc"
    echo "Check the log file for more details: $LOGFILE"
fi