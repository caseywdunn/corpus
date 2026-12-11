"""Source-derived geometry regression; run against an explicitly selected Corpus tree.

The first layout reduces the Rossi pages to boxes and short invented captions.
Numbers/pages differ from the paper to guard against a paper-specific repair.
No original PDF, extracted image, or full caption text is distributed here.
"""

import unittest
from types import SimpleNamespace as NS

from pipeline.figures import (
    _text_fragments,
    expand_plate_figures,
    extract_caption_info,
    plate_legend_entries,
)


def provenance(page, box):
    left, bottom, right, top = box
    return NS(page_no=page, bbox=NS(l=left, b=bottom, r=right, t=top))


def text(page, box, value):
    return NS(text=value, label="caption", prov=[provenance(page, box)])


def picture(page, box, caption=None):
    refs = [] if caption is None else [NS(resolve=lambda document: caption)]
    return NS(prov=[provenance(page, box)], captions=refs)


def boundary_layout():
    # The true local caption overlaps the layout model's image crop by 40 pt.
    # The preceding figure's caption is separated from it by 38 pt above.
    preceding = text(14, [72, 707, 527, 767], "Figure 16. A rectangular tree.")
    local = text(14, [72, 326, 527, 509], "Figure 17. Two circular trees.")
    prior_image = picture(13, [82, 141, 520, 767])
    local_image = picture(14, [74, 469, 514, 669], preceding)
    return NS(pictures=[prior_image, local_image], texts=[preceding, local])


class CaptionOwnershipTests(unittest.TestCase):
    def test_overlapping_own_caption_defeats_wrong_structural_link(self):
        doc = boundary_layout()
        result = extract_caption_info(doc.pictures[1], doc)
        self.assertEqual(result["figure_number"], "17")
        self.assertEqual(result["caption_status"], "bound")
        rejected = [c for c in result["caption_candidates"]
                    if c["caption_source"] == "docling_caption_link"]
        self.assertEqual(rejected[0]["rejection_reason"],
                         "materially_closer_same_page_candidate")

    def test_separately_captioned_next_image_does_not_steal_prior_caption(self):
        doc = boundary_layout()
        result = extract_caption_info(doc.pictures[0], doc)
        self.assertEqual(result["figure_number"], "16")
        self.assertEqual(result["caption_page_distance"], 1)
        self.assertEqual(result["caption_confidence"], "low")
        self.assertEqual(result["caption_status"], "uncertain")
        local = [c for c in result["caption_candidates"]
                 if c["figure_number"] == "17"]
        self.assertEqual(local[0]["rejection_reason"],
                         "substantial_picture_on_caption_page")

    def test_plate_expansion_does_not_duplicate_the_next_image(self):
        doc = boundary_layout()
        items = []
        for idx, pic in enumerate(doc.pictures, 1):
            prov = pic.prov[0]
            box = prov.bbox
            items.append({"docling_idx": idx, "page": prov.page_no,
                          "bbox": [box.l, box.b, box.r, box.t],
                          **extract_caption_info(pic, doc)})
        legends = {14: plate_legend_entries([
            {"text": value, "bbox": box}
            for item in doc.texts for value, box, page in _text_fragments(item)
        ])}
        result = expand_plate_figures(items, legends)
        self.assertEqual([(x["docling_idx"], x["figure_number"]) for x in result],
                         [(1, "16"), (2, "17")])
        self.assertFalse(any(x.get("shares_image_with") for x in result))

    def test_unopposed_facing_page_caption_remains_available(self):
        caption = text(2, [40, 600, 480, 700], "Figure 24. A facing-page legend.")
        image = picture(1, [40, 100, 480, 700])
        doc = NS(pictures=[image], texts=[caption])
        result = extract_caption_info(image, doc)
        self.assertEqual(result["figure_number"], "24")
        self.assertEqual(result["caption_status"], "uncertain")

    def test_ambiguous_next_page_image_still_blocks_cross_page_guess(self):
        doc = boundary_layout()
        doc.texts = doc.texts[:1]
        result = extract_caption_info(doc.pictures[0], doc)
        self.assertIsNone(result["figure_number"])
        self.assertEqual(result["caption_status"], "unbound")
        self.assertEqual(result["caption_candidates"][0]["rejection_reason"],
                         "substantial_picture_on_caption_page")

    def test_valid_caption_above_image_is_not_replaced_by_farther_caption(self):
        above = text(1, [40, 610, 480, 650], "Figure 9. A valid caption above.")
        below = text(1, [40, 250, 480, 300], "Figure 10. A distant other caption.")
        image = picture(1, [40, 400, 480, 600], above)
        result = extract_caption_info(image, NS(pictures=[image], texts=[above, below]))
        self.assertEqual(result["figure_number"], "9")
        self.assertEqual(result["caption_source"], "docling_caption_link")

    def test_small_distance_difference_does_not_defeat_structural_link(self):
        above = text(1, [40, 620, 480, 650], "Figure 9. A caption above.")
        below = text(1, [40, 370, 480, 405], "Figure 10. A possible caption below.")
        image = picture(1, [40, 400, 480, 600], above)
        result = extract_caption_info(image, NS(pictures=[image], texts=[above, below]))
        self.assertEqual(result["figure_number"], "9")

    def test_matching_preceding_plate_legend_still_expands(self):
        entries = plate_legend_entries([
            {"text": "PLATE IV.", "bbox": [10, 700, 500, 720]},
            {"text": "Fig. 21. First engraving.", "bbox": [10, 600, 500, 620]},
            {"text": "Fig. 22. Second engraving.", "bbox": [10, 500, 500, 520]},
        ])
        plate = {"docling_idx": 1, "page": 3, "bbox": [10, 20, 500, 720],
                 "caption_text": "PLATE IV.", "figure_number": "4"}
        result = expand_plate_figures([plate], {2: entries})
        self.assertEqual([x["figure_number"] for x in result], ["4", "21", "22"])
        self.assertEqual([x.get("shares_image_with") for x in result], [None, 1, 1])


if __name__ == "__main__":
    unittest.main()


def test_prose_in_adjacent_column_cannot_win_on_vertical_overlap():
    # Totton p. 189 has one image with its own caption underneath, beside
    # a prose column referencing a different plate at the image's mid-height.
    image = picture(1, [65, 425, 228, 753])
    caption = text(1, [65, 358, 224, 410], "Figure 121. A nectophore.")
    side = text(1, [328, 455, 477, 463], "Plate XX. See the related figure.")
    document = NS(pictures=[image], texts=[side, caption])
    assert extract_caption_info(image, document)["figure_number"] == "121"


def test_inside_labels_retain_edge_order_on_a_composite_plate():
    image = picture(1, [100, 60, 480, 530])
    mid = text(1, [340, 130, 390, 135], "Figure 57. Another drawing.")
    edge = text(1, [150, 61, 195, 67], "Figure 55. A drawing.")
    document = NS(pictures=[image], texts=[mid, edge])
    assert extract_caption_info(image, document)["figure_number"] == "55"
