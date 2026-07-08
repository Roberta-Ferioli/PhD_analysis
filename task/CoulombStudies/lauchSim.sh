LOGFILE="output.log"
o2-analysis-cf-femto-pion-fraction -b --configuration json://configuration.json --shm-segment-size 75000000000000 --aod-memory-rate-limit 5000000000000|
#o2-analysis-ft0-corrected-table -b --configuration json://configuration.json | 
#o2-analysis-multcenttable -b --configuration json://configuration.json | 
o2-analysis-event-selection-service -b --configuration json://configuration.json | 
o2-analysis-propagationservice -b --configuration json://configuration.json --aod-file @Coulomb_input_file.txt > $LOGFILE

#o2-analysis-trackselection -b --configuration json://configuration.json 

#report the status of the workflow
rc=$?
if [ $rc -eq 0 ]; then
    echo "Workflow finished successfully"
else
    echo "Error: Workflow failed with status $rc"
    echo "Check the log file for more details: $LOGFILE"
    exit $rc
fi