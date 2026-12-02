import pytest
import os
import json
import csv
from dme.MainBase import MainBase

inputs = "inputs/"
outputs = "outputs/"
alignment_tool = "blast"
working_directory = os.getcwd()

# Run all tests with
# pytest test_4.py -v -rxs --color=auto --durations=0
# or
# pytest test_4.py -v -rxs --color=auto --durations=0 -k "mutation"


@pytest.fixture
def dme():
    return MainBase(api=True)


def run_dme(dme, input_type, input_sequence, output_file):
    parser = dme.main_args()
    dme.main_run(parser.parse_args([
        '--input_type', input_type,
        '--input_sequence', input_sequence,
        '--output_file', output_file,
        '--alignment_tool', alignment_tool,
        # '--clean',
        '--include_loose',
        '--include_nudge',
        '--low_quality',
        '--debug',
        '--local'
    ]))


def check_mutation(filepath, hmdm, mutation):
    filename = os.path.basename(filepath)
    f = os.path.join("{}".format(filepath))
    status = False
    if os.path.isfile(f):
        with open(f, 'r') as csvfile:
            reader = csv.reader(csvfile, delimiter='\t', quotechar='|')
            for row in reader:
                if row[12] != "SNPs_in_Best_Hit_HMDM":
                    if mutation in row[12] and hmdm == row[8]:
                        status = True
        return status
    else:
        print("missing file: {}".format(f))
        return status


def validate_results(filepath, perc_identity=0, name='', type_match=''):
    pi = ""
    name = ""
    tm = ""
    f = os.path.join("{}".format(filepath))
    if os.path.isfile(f):
        with open(f) as json_file:
            json_data = json.load(json_file)
            for i in json_data:
                if i not in ["_metadata"]:
                    for j in json_data[i]:
                        for k in json_data[i][j]:
                            pi = json_data[str(i)][str(j)]["perc_identity"]
                            name = json_data[str(i)][str(j)]["HMDM_name"]
                            tm = json_data[str(i)][str(j)]["type_match"]
                        if pi == perc_identity and name == name and tm == type_match:
                            return True
            return False
    else:
        print("missing file: {}".format(f))
        return False


def test_dme_variant_with_mutation_R506S_model(dme):

    filename = "dadh.fasta"
    output_file = os.path.join(
        working_directory, outputs, "{}.json".format(filename))
    output_file_tab = os.path.join(
        working_directory, outputs, "{}.txt".format(filename))
    run_dme(dme, 'protein', os.path.join(
        working_directory, inputs, filename), output_file)

    assert validate_results(
        output_file, 99.9, 'dadh', 'Strict') == True and check_mutation(output_file_tab, "dadh", "R506S") == True


def test_dme_variant_with_mutation_S500C_model(dme):

    filename = "dadh.fasta"
    output_file = os.path.join(
        working_directory, outputs, "{}.json".format(filename))
    output_file_tab = os.path.join(
        working_directory, outputs, "{}.txt".format(filename))
    run_dme(dme, 'protein', os.path.join(
        working_directory, inputs, filename), output_file)

    assert validate_results(
        output_file, 99.9, 'dadh', 'Strict') == True and check_mutation(output_file_tab, "dadh", "S500C") == True
