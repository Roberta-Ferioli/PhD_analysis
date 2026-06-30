LOGFILE="output.log"
o2-analysis-cf-femto-pion-fraction -b --configuration json://configuration.json --shm-segment-size 75000000000000 --aod-memory-rate-limit 5000000000000|
o2-analysis-pid-tof-base -b --configuration json://configuration.json --shm-segment-size 75000000000000 --aod-memory-rate-limit 5000000000000| 
o2-analysis-ft0-corrected-table -b --configuration json://configuration.json --shm-segment-size 75000000000000 --aod-memory-rate-limit 5000000000000|
o2-analysis-timestamp -b --configuration json://configuration.json --shm-segment-size 75000000000000 --aod-memory-rate-limit 5000000000000| 
o2-analysis-multiplicity-table -b --configuration json://configuration.json --shm-segment-size 75000000000000 --aod-memory-rate-limit 5000000000000| 
o2-analysis-mccollision-converter -b --configuration json://configuration.json --shm-segment-size 75000000000000 --aod-memory-rate-limit 5000000000000|
#o2-analysis-bc-converter -b --configuration json://configuration.json --shm-segment-size 750000000000 --aod-memory-rate-limit 50000000000| 
#o2-analysis-tracks-extra-converter -b --configuration json://configuration.json --shm-segment-size 750000000000 --aod-memory-rate-limit 50000000000| 
o2-analysis-track-propagation -b --configuration json://configuration.json --shm-segment-size 75000000000000 --aod-memory-rate-limit 5000000000000|
o2-analysis-trackselection -b --configuration json://configuration.json --shm-segment-size 75000000000000 --aod-memory-rate-limit 5000000000000|
#o2-analysis-collision-converter -b --configuration json://configuration.json --shm-segment-size 750000000000 --aod-memory-rate-limit 50000000000|
o2-analysis-event-selection -b --configuration json://configuration.json --shm-segment-size 75000000000000 --aod-memory-rate-limit 5000000000000 --aod-file @Coulomb_input_file.txt > $LOGFILE


#report the status of the workflow
rc=$?
if [ $rc -eq 0 ]; then
    echo "Workflow finished successfully"
else
    echo "Error: Workflow failed with status $rc"
    echo "Check the log file for more details: $LOGFILE"
    exit $rc
fi