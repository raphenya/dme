import csv
from dme.settings import *
from operator import itemgetter, attrgetter
from collections import OrderedDict
import Bio
from Bio.Blast import NCBIXML
import subprocess


class ConvertJsonToTSV(object):

    def __init__(self, filepath, homolog_file=None, variant_file=None, overexpression_file=None, rrna_file=None,
                 local_database=False, debug=False):
        f_path, f_name = os.path.split(filepath)
        name, ext = os.path.splitext(f_name)
        self.filepath = os.path.join(f_path, "{}.json".format(f_name))
        if ext.lower() == ".json":
            self.filepath = os.path.join(f_path, "{}{}".format(name, ext))
        self.homolog_file = homolog_file
        self.variant_file = variant_file
        self.overexpression_file = overexpression_file
        self.rrna_file = rrna_file
        self.db = path
        self.data = data_path
        if local_database:
            self.db = LOCAL_DATABASE
            self.data = LOCAL_DATABASE

        self.debug = debug

        if self.debug:
            logger.setLevel(10)

    def __repr__(self):
        """Returns ConvertJsonToTSV class full object."""
        return "ConvertJsonToTSV({}".format(self.__dict__)

    def parse_jsons(self, part, data):
        if part is not None:
            if data.keys():
                for k1, v1 in part.items():
                    if k1 in data:
                        data[k1].update(v1)
                    elif k1 not in data:
                        data[k1] = v1
            else:
                data.update(part)
        return data

    def combine_jsons(self):
        if self.homolog_file is not None and self.variant_file is not None and self.overexpression_file is not None and self.rrna_file is not None:
            data = {}
            if os.path.isfile(self.homolog_file):
                with open(self.homolog_file) as hf:
                    homolog = json.load(hf)
                    data = self.parse_jsons(homolog, data)
            if os.path.isfile(self.variant_file):
                with open(self.variant_file) as vf:
                    variant = json.load(vf)
                    data = self.parse_jsons(variant, data)

            if os.path.isfile(self.overexpression_file):
                with open(self.overexpression_file) as of:
                    overexpression = json.load(of)
                    data = self.parse_jsons(overexpression, data)

            if os.path.isfile(self.rrna_file):
                with open(self.rrna_file) as rf:
                    rrna = json.load(rf)
                    # if rrna is not None:
                    data = self.parse_jsons(rrna, data)

            with open(self.filepath, "w") as outfile:
                json.dump(data, outfile)

    def get_strains(self, seqs):
        """seqs: dict {orf_name: sequence}. Returns {orf_name: [strain, pident]}."""
        names = list(seqs)

        # Use numeric IDs so ORF names with spaces don't break qseqid parsing
        query = "".join(f">q{i}\n{seqs[n]}\n" for i,
                        n in enumerate(names) if seqs[n])

        results = {n: ["N/A", ""] for n in names}
        if not query:
            return results

        cmd = [
            "blastn", "-task", "megablast",
            "-db", os.path.join(self.db, "strains.db"),
            "-outfmt", "6 qseqid stitle pident bitscore",
            "-max_target_seqs", "5", "-max_hsps", "1",
            "-evalue", "1e-10",
            "-num_threads", str(os.cpu_count() or 1),
        ]
        # logger.info(cmd)
        out = subprocess.run(cmd, input=query, capture_output=True,
                             text=True, check=True).stdout

        best = {}
        for line in out.splitlines():
            qid, rest = line.split("\t", 1)
            stitle, pident, bitscore = rest.rsplit("\t", 2)
            bs = float(bitscore)
            if qid not in best or bs > best[qid][2]:
                best[qid] = (stitle, round(float(pident), 2), bs)

        for i, n in enumerate(names):
            if f"q{i}" in best:
                s, p, _ = best[f"q{i}"]
                results[n] = [s, p]
            elif seqs[n]:
                results[n] = ["", ""]
        return results

    def run(self):
        if os.path.isfile(self.filepath):
            f_path, f_name = os.path.split(self.filepath)
            with open(os.path.join(f_path, "{}.txt".format(os.path.splitext(f_name)[0])), "w") as af:
                writer = csv.writer(af, delimiter='\t', dialect='excel')
                writer.writerow(["ORF_ID",
                                 "Contig",
                                 "Start",
                                 "Stop",
                                 "Orientation",
                                 "Cut_Off",
                                 "Pass_Bitscore",
                                 "Best_Hit_Bitscore",
                                 "Best_Hit_HMDM",
                                 "Best_Identities",
                                 "HMDM",
                                 "Model_type",
                                 "SNPs_in_Best_Hit_HMDM",
                                 "Other_SNPs",
                                 "Drug Class",
                                 "Mechanism",
                                 "Gene Family",
                                 "Predicted_DNA",
                                 "Predicted_Protein",
                                 "HMDM_Protein_Sequence",
                                 "Percentage Length of Reference Sequence",
                                 "ID",
                                 "Model_ID",
                                 "Nudged",
                                 "Note",
                                 "Percent_Positives",
                                 "Drug",
                                 "Strain",
                                 "Strain_Indentites"])

                if os.path.isfile(self.filepath):
                    with open(self.filepath) as dme_file:
                        dme_data = json.load(dme_file)
                    try:
                        del dme_data["_metadata"]
                    except:
                        pass

                    for hsp in dme_data:
                        order_perfect = []
                        order_loose = []
                        order_strict = []
                        dna = 0
                        cgList = []
                        hitID = []
                        temp2 = []
                        temp3 = []
                        best_snps = ""
                        other_snps = ""

                        nudged = ""
                        note = ""
                        orf_start_possible = ""
                        orf_end_possible = ""
                        orf_dna_sequence_possible = ""
                        orf_prot_sequence_possible = ""

                        for hit in dme_data[hsp]:
                            if dme_data[hsp][hit]["type_match"] == "Perfect":
                                order_perfect.append((
                                    hit, dme_data[hsp][hit]["bit_score"], dme_data[hsp][hit]["perc_identity"]
                                ))

                            if dme_data[hsp][hit]["type_match"] == "Strict":
                                order_strict.append((
                                    hit, dme_data[hsp][hit]["bit_score"], dme_data[hsp][hit]["perc_identity"]
                                ))

                            if dme_data[hsp][hit]["type_match"] == "Loose":
                                order_loose.append((
                                    hit, dme_data[hsp][hit]["bit_score"], dme_data[hsp][hit]["perc_identity"]
                                ))

                        ordered = []
                        # sort by bitscore and percent identity
                        if len(order_perfect) > 0:
                            ordered = sorted(order_perfect, key=itemgetter(
                                1, 2), reverse=True).pop(0)
                        elif len(order_strict) > 0:
                            ordered = sorted(order_strict, key=itemgetter(
                                1, 2), reverse=True).pop(0)
                        else:
                            ordered = sorted(order_loose, key=itemgetter(
                                1, 2), reverse=True).pop(0)

                        ordered = [i for i in ordered]
                        orf_strains = {}
                        if "orf_dna_sequence" in dme_data[hsp][ordered[0]]:
                            dna = 1

                            orf_seqs = {
                                hit["orf_from"]: hit["orf_dna_sequence"]
                                for hits in dme_data.values()
                                for hit in hits.values()
                                if hit["type_match"] in ("Perfect", "Strict")
                            }

                            orf_strains = self.get_strains(orf_seqs)

                        if "HMDM_category" in dme_data[hsp][ordered[0]]:
                            for aroctkey in dme_data[hsp][hit]["HMDM_category"]:
                                cgList.append(str(
                                    dme_data[hsp][hit]["HMDM_category"][aroctkey]["category_hmdm_name"].encode('ascii',
                                                                                                               'replace').decode(
                                        "utf-8")))
                        if "hsp_num:" in dme_data[hsp][ordered[0]]:
                            hitID.append(dme_data[hsp][ordered[0]])

                        match_dict = {}

                        if "nudged" in dme_data[hsp][ordered[0]].keys():
                            nudged = dme_data[hsp][ordered[0]]["nudged"]

                        if "orf_start_possible" in dme_data[hsp][ordered[0]].keys():
                            orf_start_possible = dme_data[hsp][ordered[0]
                                                               ]["orf_start_possible"]

                        if "orf_end_possible" in dme_data[hsp][ordered[0]].keys():
                            orf_end_possible = dme_data[hsp][ordered[0]
                                                             ]["orf_end_possible"]

                        if "note" in dme_data[hsp][ordered[0]].keys():
                            note = dme_data[hsp][ordered[0]]["note"]

                        if "orf_dna_sequence_possible" in dme_data[hsp][ordered[0]].keys():
                            orf_dna_sequence_possible = dme_data[hsp][ordered[0]
                                                                      ]["orf_dna_sequence_possible"]

                        if "orf_prot_sequence_possible" in dme_data[hsp][ordered[0]].keys():
                            orf_prot_sequence_possible = dme_data[hsp][ordered[0]
                                                                       ]["orf_prot_sequence_possible"]

                        if dna == 1:
                            if nudged == True and dme_data[hsp][ordered[0]]["type_match"] == "Perfect":
                                orf_start = orf_start_possible
                                orf_end = orf_end_possible
                                orf_dna = orf_dna_sequence_possible
                                orf_prot = orf_prot_sequence_possible
                            else:
                                orf_start = dme_data[hsp][ordered[0]
                                                          ]["orf_start"]
                                orf_end = dme_data[hsp][ordered[0]]["orf_end"]
                                orf_dna = dme_data[hsp][ordered[0]
                                                        ]["orf_dna_sequence"]
                                orf_prot = dme_data[hsp][ordered[0]
                                                         ]["orf_prot_sequence"]

                            if len(dme_data[hsp]) != 0:
                                if dme_data[hsp][hit]["model_type_id"] == 41091:
                                    if "snp" in dme_data[hsp][ordered[0]]:
                                        for x in dme_data[hsp].values():
                                            if "snp" in x.keys():
                                                if x['model_id'] == dme_data[hsp][ordered[0]]['model_id']:
                                                    temp2.append(
                                                        x["snp"]["original"] + str(x["snp"]["position"]) + x["snp"][
                                                            "change"])
                                                    best_snps = ', '.join(
                                                        temp2)
                                                else:
                                                    temp3.append(
                                                        x["snp"]["original"] + str(x["snp"]["position"]) + x["snp"][
                                                            "change"] + ":" + x['model_id'])
                                                    other_snps = ', '.join(
                                                        temp3)
                                    else:
                                        best_snps = "n/a"
                                        other_snps = "n/a"
                                elif dme_data[hsp][hit]["model_type_id"] in [55]:
                                    if "snp" in dme_data[hsp][ordered[0]]:
                                        for x in dme_data[hsp].values():
                                            if "snp" in x.keys():
                                                if x['model_id'] == dme_data[hsp][ordered[0]]['model_id']:
                                                    temp2.append(
                                                        x["snp"]["original"] + str(x["snp"]["position"]) + x["snp"][
                                                            "change"])
                                                    best_snps = ', '.join(
                                                        temp2)
                                                else:
                                                    temp3.append(
                                                        x["snp"]["original"] + str(x["snp"]["position"]) + x["snp"][
                                                            "change"] + ":" + x['model_id'])
                                                    other_snps = ', '.join(
                                                        temp3)
                                            # add unique snps
                                            temp2 = list(
                                                OrderedDict.fromkeys(temp2))
                                            best_snps = ', '.join(temp2)
                                            temp3 = list(
                                                OrderedDict.fromkeys(temp3))
                                            other_snps = ', '.join(temp3)
                                    else:
                                        best_snps = "n/a"
                                        other_snps = "n/a"
                                elif dme_data[hsp][hit]["model_type_id"] == 54:
                                    best_snps = "n/a"
                                    other_snps = "n/a"
                                if not other_snps:
                                    other_snps = "n/a"

                                if dme_data[hsp][hit]["model_type_id"] in [40295]:
                                    percentage_length_reference_sequence = format(((orf_end - orf_start) /
                                                                                   len(dme_data[hsp][ordered[0]][
                                                                                       "dna_sequence_from_hmdm"])) * 100,
                                                                                  '.2f')
                                else:
                                    percentage_length_reference_sequence = format(
                                        (len(dme_data[hsp][ordered[0]]["orf_prot_sequence"]) /
                                         len(dme_data[hsp][ordered[0]]["sequence_from_hmdm"])) * 100, '.2f')

                                strain = ""
                                strain_percent_identity = ""
                                # only populate strain information for Perfect and Strict hits
                                if dme_data[hsp][ordered[0]]["type_match"] in ["Perfect", "Strict"]:
                                    strain = orf_strains[dme_data[hsp]
                                                         [ordered[0]]["orf_from"]][0]
                                    strain_percent_identity = orf_strains[dme_data[hsp]
                                                                          [ordered[0]]["orf_from"]][1]

                                match_dict[hsp] = [hsp,
                                                   dme_data[hsp][ordered[0]
                                                                 ]["orf_from"],
                                                   orf_start,
                                                   orf_end,
                                                   dme_data[hsp][ordered[0]
                                                                 ]["orf_strand"],
                                                   dme_data[hsp][ordered[0]
                                                                 ]["type_match"],
                                                   dme_data[hsp][ordered[0]
                                                                 ]["pass_bitscore"],
                                                   dme_data[hsp][ordered[0]
                                                                 ]["bit_score"],
                                                   dme_data[hsp][ordered[0]
                                                                 ]["HMDM_name"],
                                                   dme_data[hsp][ordered[0]
                                                                 ]["perc_identity"],
                                                   dme_data[hsp][ordered[0]
                                                                 ]["HMDM_accession"],
                                                   dme_data[hsp][ordered[0]
                                                                 ]["model_type"],
                                                   best_snps,
                                                   other_snps,
                                                   "; ".join(dme_data[hsp][ordered[0]]["HMDM_category"][x][
                                                       "category_hmdm_name"] for x in
                                                       dme_data[hsp][ordered[0]
                                                                     ]["HMDM_category"]
                                                       if dme_data[hsp][ordered[0]]["HMDM_category"][x][
                                                       "category_hmdm_class_name"] == 'Drug Class'),
                                                   "; ".join(dme_data[hsp][ordered[0]]["HMDM_category"][x][
                                                       "category_hmdm_name"] for x in
                                                       dme_data[hsp][ordered[0]
                                                                     ]["HMDM_category"]
                                                       if dme_data[hsp][ordered[0]]["HMDM_category"][x][
                                                       "category_hmdm_class_name"] == 'Mechanism'),
                                                   "; ".join(dme_data[hsp][ordered[0]]["HMDM_category"][x][
                                                       "category_hmdm_name"] for x in
                                                       dme_data[hsp][ordered[0]
                                                                     ]["HMDM_category"]
                                                       if dme_data[hsp][ordered[0]]["HMDM_category"][x][
                                                       "category_hmdm_class_name"] == 'Gene Family'),
                                                   orf_dna,
                                                   orf_prot,
                                                   dme_data[hsp][ordered[0]
                                                                 ]["sequence_from_hmdm"],
                                                   # length of hsps / length reference
                                                   percentage_length_reference_sequence,
                                                   ordered[0],
                                                   dme_data[hsp][ordered[0]
                                                                 ]["model_id"],
                                                   nudged,
                                                   note,
                                                   format((dme_data[hsp][ordered[0]]["positives"] / len(
                                                       dme_data[hsp][ordered[0]]["sequence_from_hmdm"])) * 100, '.2f'),
                                                   "; ".join(dme_data[hsp][ordered[0]]["HMDM_category"][x][
                                                       "category_hmdm_name"] for x in
                                                       dme_data[hsp][ordered[0]
                                                                     ]["HMDM_category"]
                                                       if dme_data[hsp][ordered[0]]["HMDM_category"][x][
                                                       "category_hmdm_class_name"] == 'Drug'),
                                                   strain,
                                                   strain_percent_identity
                                                   ]
                            for key, value in match_dict.items():
                                writer.writerow(value)

                        else:
                            if len(dme_data[hsp]) != 0:
                                if dme_data[hsp][hit]["model_type_id"] == 41091:
                                    if "snp" in dme_data[hsp][ordered[0]]:
                                        for x in dme_data[hsp].values():
                                            if "snp" in x.keys():
                                                if x['model_id'] == dme_data[hsp][ordered[0]]['model_id']:
                                                    temp2.append(
                                                        x["snp"]["original"] + str(x["snp"]["position"]) + x["snp"][
                                                            "change"])
                                                    best_snps = ', '.join(
                                                        temp2)
                                                else:
                                                    temp3.append(
                                                        x["snp"]["original"] + str(x["snp"]["position"]) + x["snp"][
                                                            "change"] + ":" + x['model_id'])
                                                    other_snps = ', '.join(
                                                        temp3)
                                    else:
                                        best_snps = "n/a"
                                        other_snps = "n/a"
                                elif dme_data[hsp][hit]["model_type_id"] == 55:
                                    if "snp" in dme_data[hsp][ordered[0]]:
                                        for x in dme_data[hsp].values():
                                            if "snp" in x.keys():
                                                if x['model_id'] == dme_data[hsp][ordered[0]]['model_id']:
                                                    temp2.append(
                                                        x["snp"]["original"] + str(x["snp"]["position"]) + x["snp"][
                                                            "change"])
                                                    best_snps = ', '.join(
                                                        temp2)
                                                else:
                                                    temp3.append(
                                                        x["snp"]["original"] + str(x["snp"]["position"]) + x["snp"][
                                                            "change"] + ":" + x['model_id'])
                                                    other_snps = ', '.join(
                                                        temp3)
                                    else:
                                        best_snps = "n/a"
                                        other_snps = "n/a"
                                elif dme_data[hsp][hit]["model_type_id"] == 54:
                                    best_snps = "n/a"
                                    other_snps = "n/a"

                                match_dict[hsp] = [hsp, "", "", "", "",
                                                   dme_data[hsp][ordered[0]
                                                                 ]["type_match"],
                                                   dme_data[hsp][ordered[0]
                                                                 ]["pass_bitscore"],
                                                   dme_data[hsp][ordered[0]
                                                                 ]["bit_score"],
                                                   dme_data[hsp][ordered[0]
                                                                 ]["HMDM_name"],
                                                   dme_data[hsp][ordered[0]
                                                                 ]["perc_identity"],
                                                   dme_data[hsp][ordered[0]
                                                                 ]["HMDM_accession"],
                                                   dme_data[hsp][ordered[0]
                                                                 ]["model_type"],
                                                   best_snps,
                                                   other_snps,
                                                   "; ".join(dme_data[hsp][ordered[0]]["HMDM_category"][x][
                                                       "category_hmdm_name"] for x in
                                                       dme_data[hsp][ordered[0]
                                                                     ]["HMDM_category"]
                                                       if dme_data[hsp][ordered[0]]["HMDM_category"][x][
                                                       "category_hmdm_class_name"] == 'Drug Class'),
                                                   "; ".join(dme_data[hsp][ordered[0]]["HMDM_category"][x][
                                                       "category_hmdm_name"] for x in
                                                       dme_data[hsp][ordered[0]
                                                                     ]["HMDM_category"]
                                                       if dme_data[hsp][ordered[0]]["HMDM_category"][x][
                                                       "category_hmdm_class_name"] == 'Mechanism'),
                                                   "; ".join(dme_data[hsp][ordered[0]]["HMDM_category"][x][
                                                       "category_hmdm_name"] for x in
                                                       dme_data[hsp][ordered[0]
                                                                     ]["HMDM_category"]
                                                       if dme_data[hsp][ordered[0]]["HMDM_category"][x][
                                                       "category_hmdm_class_name"] == 'Gene Family'),
                                                   "",
                                                   dme_data[hsp][ordered[0]
                                                                 ]["orf_prot_sequence"],
                                                   dme_data[hsp][ordered[0]
                                                                 ]["sequence_from_hmdm"],
                                                   format((len(dme_data[hsp][ordered[0]]["orf_prot_sequence"]) / len(
                                                       dme_data[hsp][ordered[0]]["sequence_from_hmdm"])) * 100, '.2f'),
                                                   ordered[0],
                                                   dme_data[hsp][ordered[0]
                                                                 ]["model_id"],
                                                   nudged,
                                                   note,
                                                   format((dme_data[hsp][ordered[0]]["positives"] / len(
                                                       dme_data[hsp][ordered[0]]["sequence_from_hmdm"])) * 100, '.2f'),
                                                   "; ".join(dme_data[hsp][ordered[0]]["HMDM_category"][x][
                                                       "category_hmdm_name"] for x in
                                                       dme_data[hsp][ordered[0]
                                                                     ]["HMDM_category"]
                                                       if dme_data[hsp][ordered[0]]["HMDM_category"][x][
                                                       "category_hmdm_class_name"] == 'Drug'),
                                                   "",
                                                   ""
                                                   ]

                            for key, value in match_dict.items():
                                writer.writerow(value)

    def manual():
        h = {}
        h["ORF_ID"] = "Open Reading Frame identifier (internal to DME)"
        h["Contig"] = "Source Sequence"
        h["Start"] = "Start co-ordinate of ORF"
        h["Stop"] = "End co-ordinate of ORF"
        h["Orientation"] = "Strand of ORF"
        h["Cut_Off"] = "DME Detection Paradigm"
        h["Pass_Bitscore"] = "STRICT detection model bitscore value cut-off"
        h["Best_Hit_Bitscore"] = "bitscore value of match to top hit in HMDM"
        h["Best_Hit_HMDM"] = "HMDM term of top hit in HMDM"
        h["Best_Identities"] = "Percent identity of match to top hit in HMDM"
        h["HMDM"] = "HMDM accession of top hit in HMDM"
        h["Model_type"] = "HMDM detection model type"
        h["SNPs_in_Best_Hit_HMDM"] = "Mutations observed in the HMDM term of top hit in HMDM (if applicable)"
        h["Other_SNPs"] = "Mutations observed in HMDM terms of other hits indicated by model id (if applicable)"
        h["Drug Class"] = "HMDM Categorization"
        h["Mechanism"] = "HMDM Categorization"
        h["Gene Family"] = "HMDM Categorization"
        h["Predicted_DNA"] = "ORF predicted nucleotide sequence"
        h["Predicted_Protein"] = "ORF predicted protein sequence"
        h["HMDM_Protein_Sequence"] = "Protein sequence of top hit in HMDM"
        h["Percentage Length of Reference Sequence"] = "Percentage Length of Reference Sequence"
        h["ID"] = "HSP identifier (internal to DME)"
        h["Model_ID"] = "HMDM detection model id"
        h["Percent_Positives"] = "Percent positives value of match to top hit in HMDM"
        h["Drug"] = "Drug(s) metabolized by enzyme"
        h["Strain"] = "Bacterial strain carrying drug-metabolizing enzyme"
        h["Strain_Indentites"] = "Percent identify for top hit to bacterial strain"
        print("\n")
        print("COLUMN", "\t\t\t", "HELP_MESSAGE")
        for i in h:
            print(i, "\t\t\t", h[i])
        print("\n")
