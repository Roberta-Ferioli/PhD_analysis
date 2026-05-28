#!/usr/bin/env python3

import os
import re
import sys


def generate_copy_list(input_txt, output_txt, local_base_dir):

    pattern = re.compile(r"hy_(\d+)/AOD/(\d+)/AO2D.root")

    with open(input_txt, "r") as fin, open(output_txt, "w") as fout:

        for line in fin:

            alien_path = line.strip()

            if not alien_path:
                continue

            match = pattern.search(alien_path)

            if not match:
                print(f"Skipping malformed line: {alien_path}")
                continue

            hy_number = match.group(1)
            aod_number = match.group(2)

            local_dir = os.path.join(
                local_base_dir,
                f"hy_{hy_number}"
            )

            local_filename = f"AO2D_{aod_number}.root"

            local_full_path = os.path.join(
                local_dir,
                local_filename
            )

            command = (
                f"{alien_path} "
                f"file://{local_full_path}"
            )

            fout.write(command + "\n")

    print(f"Created: {output_txt}")


if __name__ == "__main__":

    if len(sys.argv) != 4:
        print("Usage:")
        print("python make_download_list.py input.txt output.txt /local/output/path")
        sys.exit(1)

    input_txt = sys.argv[1]
    output_txt = sys.argv[2]
    local_base_dir = sys.argv[3]

    generate_copy_list(
        input_txt,
        output_txt,
        local_base_dir
    )

    print("\nDone.")