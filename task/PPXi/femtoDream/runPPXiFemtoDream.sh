
LOGFILE="output.log"

CONF="-b --configuration json://configuration_me.json --shm-segment-size 750000000000"
OUTPUT_DIR="OutputDirector_me.json"



o2-analysis-cf-femtodream-triplet-track-track-cascade $CONF | 
	o2-analysis-cf-femtodream-producer $CONF | 
	o2-analysis-trackselection $CONF | 
	o2-analysis-ft0-corrected-table $CONF | 
	o2-analysis-pid-tof-merge $CONF | 
	o2-analysis-tracks-extra-v002-converter $CONF | 
	o2-analysis-multcenttable $CONF | 
	o2-analysis-event-selection-service $CONF | 
	o2-analysis-propagationservice $CONF | 
	o2-analysis-pid-tpc-service $CONF --aod-file @input_data.txt --aod-writer-json $OUTPUT_DIR > $LOGFILE 2>&1

# report the status of the workflow
rc=$?
if [ $rc -eq 0 ]; then
    echo "Workflow finished successfully"
else
    echo "Error: Workflow failed with status $rc"
    echo "Check the log file for more details: $LOGFILE"
    #exit $rc
fi