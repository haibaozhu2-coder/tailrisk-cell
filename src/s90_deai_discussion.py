# -*- coding: utf-8 -*-
"""s90_deai_discussion.py — 拆解 Discussion 三要点脚手架为三个独立段落。"""
import os

REP = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                    "..", "reports"))

OLD = ('Three points deserve emphasis. First, the identification of '
       'SAC/kinetochore machinery as the dominant hidden-risk category is '
       'mechanistically plausible and actionable: these are precisely the '
       'perturbations whose population mean stays benign while a minority of '
       'cells suffer mitotic catastrophe, and they are common off-target '
       'classes of cell-cycle and replication genes. Second, the negative '
       'dose-response association cautions against interpreting tail risk as '
       'a simple function of perturbation strength; mosaic or incomplete '
       'knockdown may itself generate tails, a hypothesis testable in '
       'guide-level analyses of the same data. Third, four pretrained model '
       'families (spanning GNN, foundation-transformer, and world-model '
       'designs) carried little or no tail information, whereas a simple '
       '5-nearest-neighbor lookup over measured signatures achieved an AUROC '
       'of 0.90. This result is consistent with the broader evidence that '
       'generative perturbation models do not yet encode '
       'perturbation-outcome knowledge [12,14], and reframes the practical '
       'question from "which model simulates the cell" to "which measured '
       'neighbors carry the answer". The same holds for distribution-level '
       'adjustments: a tail-weighted, stochastic variant of the CellOT '
       'transport map (Methods), trained and evaluated under the '
       'pre-registered protocol on five genes, underestimated severe-cell '
       'fractions by one to two orders of magnitude (Spearman 0.56 and 0.10 '
       'in two hyperparameter regimes; mode collapse in the second). This is '
       'consistent with the structural limitation that transport maps cannot '
       'generate cell states outside the control manifold.')

NEW = ('The identification of SAC/kinetochore machinery as the dominant '
       'hidden-risk category is mechanistically plausible and actionable. '
       'These are precisely the perturbations whose population mean stays '
       'benign while a minority of cells suffer mitotic catastrophe, and they '
       'are common off-target classes of cell-cycle and replication genes.\n'
       '\n'
       'The negative dose-response association cautions against interpreting '
       'tail risk as a simple function of perturbation strength. Mosaic or '
       'incomplete knockdown may itself generate tails, a hypothesis testable '
       'in guide-level analyses of the same data.\n'
       '\n'
       'Four pretrained model families (spanning GNN, foundation-transformer, '
       'and world-model designs) carried little or no tail information, '
       'whereas a simple 5-nearest-neighbor lookup over measured signatures '
       'achieved an AUROC of 0.90. This result is consistent with the broader '
       'evidence that generative perturbation models do not yet encode '
       'perturbation-outcome knowledge [12,14], and reframes the practical '
       'question from "which model simulates the cell" to "which measured '
       'neighbors carry the answer". The same holds for distribution-level '
       'adjustments. A tail-weighted, stochastic variant of the CellOT '
       'transport map (Methods), trained and evaluated under the '
       'pre-registered protocol on five genes, underestimated severe-cell '
       'fractions by one to two orders of magnitude (Spearman 0.56 and 0.10 '
       'in two hyperparameter regimes; mode collapse in the second). This is '
       'consistent with the structural limitation that transport maps cannot '
       'generate cell states outside the control manifold.')


def main():
    for f in ["06_研究文章_manuscript_EN.md", "07_NC_manuscript_EN.md"]:
        p = os.path.join(REP, f)
        t = open(p, encoding="utf-8").read()
        if OLD in t:
            t = t.replace(OLD, NEW)
            open(p, "w", encoding="utf-8").write(t)
            print(f, "scaffold removed")
        else:
            print(f, "MISS scaffold")


if __name__ == "__main__":
    main()
