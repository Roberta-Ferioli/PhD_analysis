import os


dirs_file = '/home/feriorob/data/PPXi/September_data_new_framework/2026dir/2026_file_list.txt'

## read lines from file, each line is a directory
with open(dirs_file) as f:
    ## READ LINE BY LINE
    for iline, line in enumerate(f):
        ## REMOVE NEW LINE CHARACTER
        line = line.strip()
        ## CHECK IF LINE IS A DIRECTORY
        ## take last word after '/'
        local_dir = line.split('/')[-1]
        if os.path.isdir(local_dir):
            print(f"{local_dir} is already a directory, cleaning it")
            ## REMOVE ALL FILES IN DIRECTORY
            os.system(f"rm -rf {local_dir}/*")
        else:
            ## CREATE DIRECTORY
            print(f"{local_dir} is not a directory, creating it")
            os.system(f"mkdir -p {local_dir}")
            print(f"{local_dir} created")
    
        ## copy files from source to destination
        os.system(f'alien.py cp {line}/AnalysisResults.root file:{local_dir}/AnalysisResults.root')
        print(f"copied {line}/AnalysisResults.root to {local_dir}/AnalysisResults.root")