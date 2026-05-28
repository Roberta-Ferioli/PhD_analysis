#!/usr/bin/env python3

import os
import re
import sys


def create_directories(input_txt, base_output_dir):
    """
    Create one local directory for each hy_xxxxxxx job.
    """

    pattern = re.compile(r"hy_(\d+)")

    created = set()

    with open(input_txt, "r") as f:
        for line in f:
            line = line.strip()

            if not line:
                continue

            match = pattern.search(line)

            if not match:
                continue

            hy_number = match.group(1)

            folder_name = f"hy_{hy_number}"

            full_path = os.path.join(base_output_dir, folder_name)

            if full_path not in created:
                os.makedirs(full_path, exist_ok=True)
                created.add(full_path)

                print(f"Created: {full_path}")


if __name__ == "__main__":

    if len(sys.argv) != 3:
        print("Usage:")
        print("python create_dirs.py input.txt /local/output/path")
        sys.exit(1)

    input_txt = sys.argv[1]
    base_output_dir = sys.argv[2]

    create_directories(input_txt, base_output_dir)

    print("\nDone.")