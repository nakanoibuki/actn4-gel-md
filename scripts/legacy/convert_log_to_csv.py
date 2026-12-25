import sys
import re
import csv

def convert_log_H_to_csv(input_filepath, output_filepath):
    """
    Converts log_H.txt (key-value pair blocks) to a CSV file.
    """
    data_blocks = []
    current_block = {}
    all_keys = []

    try:
        with open(input_filepath, 'r') as infile:
            for line in infile:
                line = line.strip()
                if not line:
                    continue

                if line.startswith("Final structure:"):
                    if current_block: # Save previous block if exists
                        data_blocks.append(current_block)
                    current_block = {"Final structure": line.split(": ", 1)[1]}
                else:
                    parts = line.split(": ", 1)
                    if len(parts) == 2:
                        key = parts[0].strip()
                        value = parts[1].strip()
                        current_block[key] = value
                        if key not in all_keys:
                            all_keys.append(key)
            if current_block: # Add the last block
                data_blocks.append(current_block)

        # Define a consistent order for headers
        # Based on the content, ordering them logically
        ordered_headers = [
            "Final structure",
            "Epsilon",
            "k_theta",
            "Seed",
            "Average probe force x 0",
            "Average probe force x 1",
            "Average closest distance to crosslink 0",
            "Average closest distance to crosslink 1",
            "Average closest distance to crosslink 2",
            "Average closest distance to crosslink 3",
            "Average closest distance to crosslink 4",
            "Average closest distance to crosslink 5",
            "Average cos(theta) on monomer 3",
            "Average cos(theta) on monomer 15"
        ]

        # Ensure all collected keys are in the ordered_headers, and add any missing ones
        for key in all_keys:
            if key not in ordered_headers:
                ordered_headers.append(key)


        with open(output_filepath, 'w', newline='') as outfile:
            writer = csv.DictWriter(outfile, fieldnames=ordered_headers)
            writer.writeheader()
            for block in data_blocks:
                # Fill missing keys with empty strings to avoid errors
                row = {header: block.get(header, '') for header in ordered_headers}
                writer.writerow(row)

        print(f"Successfully converted '{input_filepath}' to '{output_filepath}'")

    except FileNotFoundError:
        print(f"Error: Input file '{input_filepath}' not found.")
        sys.exit(1)
    except Exception as e:
        print(f"An error occurred: {e}")
        sys.exit(1)

if __name__ == "__main__":
    if len(sys.argv) != 3:
        print("Usage: python convert_log_H_to_csv.py <input_log_H_file> <output_csv_file>")
        sys.exit(1)

    input_log_H_file = sys.argv[1]
    output_csv_file = sys.argv[2]
    convert_log_H_to_csv(input_log_H_file, output_csv_file)