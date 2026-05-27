 LOGFILE="output.log"
o2-analysis-cf-femto-producer -b --configuration json://configuration.json | 
o2-analysis-ft0-corrected-table -b --configuration json://configuration.json | 
o2-analysis-pid-tof-merge -b --configuration json://configuration.json | 
o2-analysis-tracks-extra-v002-converter -b --configuration json://configuration.json | 
o2-analysis-multcenttable -b --configuration json://configuration.json | 
o2-analysis-event-selection-service -b --configuration json://configuration.json | 
o2-analysis-propagationservice -b --configuration json://configuration.json | 
o2-analysis-pid-tpc-service -b --configuration json://configuration.json --aod-writer-json $OUTPUT_DIR --aod-file @input_data.txt > $LOGFILE

rc=$?
if [ $rc -eq 0 ]; then
    echo "Workflow finished successfully"
else
    echo "Error: Workflow failed with status $rc"
    echo "Check the log file for more details: $LOGFILE"
    #exit $rc
fi