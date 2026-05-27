#!/bin/zsh

# this has to run if the derived data are already created otherwise I need the full chain of commands
LOGFILE="output.log"
o2-analysis-cf-femtodream-pair-track-cascade -b --configuration json://configuration.json --aod-writer-json $OUTPUT_DIR --aod-file @input_data_small.txt > $LOGFILE  |
rc=$?
if [ $rc -eq 0 ]; then
    echo "Workflow finished successfully"
else
    echo "Error: Workflow failed with status $rc"
    echo "Check the log file for more details: $LOGFILE"
    #exit $rc
fi