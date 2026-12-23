# Copyright (c) 2026 European Molecular Biology Laboratory
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#    http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

import os
import sys
import tempfile
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import swissprot_fastscan as sf


MOSMO_SEQ = (
    "MEVAAAGAAAVPAALPAALVLLGLCAASAGSAQPLPGLPPLPPLPLPPGPAVAWAAALG"
    "LLAAALGLVVLLAAARRRGSPRRPLPPGPPAPLPPLPPLPPLPPLPPLPPLPPLPPLPP"
    "LPPLPPLPPLPPLPPLPPLPPLPPLPPLPPLPPLPPLPPLPPLPPLPP"
)


class SwissProtFastscanTest(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory(prefix="unifire-sprot-test-")
        self.addCleanup(self._tmp.cleanup)
        self.tmp = Path(self._tmp.name)

        self.sprot_fa = self.tmp / "uniprot_sprot.fasta"
        self.sprot_fa.write_text(
            f">sp|Q7SZ07|CP52B_XENLA Uncharacterized protein C16orf52 homolog B OS=Xenopus laevis OX=8355 PE=2 SV=1\n"
            f"{MOSMO_SEQ}\n"
            f">sp|Q8NHV5|MOSMO_HUMAN Modulator of smoothened protein (EC 3.1.1.-) OS=Homo sapiens OX=9606 GN=MOSMO PE=1 SV=1\n"
            f"{MOSMO_SEQ}\n"
            f">sp|P99999|FRAG_HUMAN Catalase (Fragment) OS=Homo sapiens OX=9606 GN=CAT PE=1 SV=1\n"
            f"MADSRDPASDQMQHWKEQRAAQKADVLTTGAGNPVGDKLNVITVGPRGPLLVQDVVFTD\n",
            encoding="utf-8",
        )

    def test_exact_and_near_exact_rescue_and_unmatched_prefilter(self):
        mutated = "M" + "D" + MOSMO_SEQ[2:]  # 1 substitution in 167 aa = 99.40% identity
        novel = "MKKLLIASLLFSSATVYGAEGFVVKDIHFEGLQRVAVGAALLSMPVRTGDTVNDEDISN"
        query_fa = self.tmp / "queries.fasta"
        query_fa.write_text(
            f">tr|A0A1234567|A0A1234567_XENTR Uncharacterized protein OS=Xenopus tropicalis OX=8364 PE=4 SV=1\n"
            f"{MOSMO_SEQ}\n"
            f">tr|A0A7654321|A0A7654321_MOUSE Uncharacterized protein OS=Mus musculus OX=10090 PE=4 SV=1\n"
            f"{mutated}\n"
            f">tr|A0A0000001|A0A0000001_BACSU Uncharacterized protein OS=Bacillus subtilis OX=1423 PE=4 SV=1\n"
            f"{novel}\n",
            encoding="utf-8",
        )

        out_tsv = self.tmp / "predictions_swissprot.out"
        unmatched_fa = self.tmp / "unmatched.fasta"
        rc = sf.main(
            [
                "-i",
                str(query_fa),
                "-s",
                str(self.sprot_fa),
                "-o",
                str(out_tsv),
                "-f",
                "TSV",
                "--min-identity",
                "0.98",
                "--unmatched-fasta",
                str(unmatched_fa),
            ]
        )
        self.assertEqual(rc, 0)

        lines = out_tsv.read_text(encoding="utf-8").strip().splitlines()
        self.assertEqual(lines[0], "Evidence\tProteinId\tAnnotationType\tValue\tStart\tEnd")
        # Q8NHV5 (PE=1, informative) must be chosen over Q7SZ07 (Uncharacterized)
        self.assertTrue(any("SwissProt:Q8NHV5\tA0A1234567\tprotein.recommendedName.fullName\tModulator of smoothened protein" in l for l in lines))
        self.assertTrue(any("SwissProt:Q8NHV5\tA0A1234567\tgene.name.primary\tMOSMO" in l for l in lines))
        self.assertTrue(any("SwissProt:Q8NHV5\tA0A7654321\tprotein.recommendedName.fullName\tModulator of smoothened protein" in l for l in lines))
        self.assertFalse(any("Q7SZ07" in l for l in lines))

        unmatched_recs = list(sf.iter_fasta(unmatched_fa))
        self.assertEqual([r.protein_id for r in unmatched_recs], ["A0A0000001"])

    def test_urml_xml_output_and_self_audit(self):
        query_fa = self.tmp / "q_xml.fasta"
        query_fa.write_text(f">RAW_QUERY_1 hypothetical\n{MOSMO_SEQ}\n", encoding="utf-8")
        out_xml = self.tmp / "predictions_swissprot.xml"
        self.assertEqual(
            sf.main(["-i", str(query_fa), "-s", str(self.sprot_fa), "-o", str(out_xml), "-f", "XML"]),
            0,
        )
        tree = ET.parse(out_xml)
        ns = {"f": "http://uniprot.org/urml/facts"}
        facts = tree.getroot().findall("f:fact", ns)
        self.assertGreaterEqual(len(facts), 3)
        self.assertEqual(facts[0].findtext("f:protein", namespaces=ns), "RAW_QUERY_1")
        self.assertEqual(facts[0].findtext("f:evidence", namespaces=ns), "SwissProt:Q8NHV5")

        audit_tsv = self.tmp / "audit.tsv"
        self.assertEqual(sf.main(["--self-audit", "-s", str(self.sprot_fa), "-o", str(audit_tsv)]), 0)
        audit_text = audit_tsv.read_text(encoding="utf-8")
        self.assertIn("Q7SZ07\tCP52B_XENLA", audit_text)
        self.assertIn("Q8NHV5\tMOSMO_HUMAN\tModulator of smoothened protein\tMOSMO", audit_text)


if __name__ == "__main__":
    unittest.main()
