<p align="center"><img src="Banner.png" width="100%"></p>

<p align="center">
Worked solutions, numerical models and PINN experiments for<br>
<b>Reitz, Milford &amp; Christy — Foundations of Electromagnetic Theory</b> (Xth ed.)
</p>

<p align="center">
<a href="Notebook/main.pdf"><b>Read the solutions (PDF)</b></a>
</p>

## About

Each problem is worked on three tracks:

- **Analytic** — full written solutions in LaTeX
- **Numerical** — Python simulations that check limits, visualize fields and test approximations
- **PINNs** — physics-informed neural networks, where they add insight

The goal is a solution set that stays open to extension: every problem can later collect
generalizations, applications, code, animations and references without changing the structure.

## Progress

<!-- PROGRESS:START -->
<p><img src="assets/progress.svg" alt="Progress: 17 of 28 problems solved"></p>

**17 / 28 problems solved · 5 with numerical checks**
<!-- PROGRESS:END -->

## Contents

1. Vector Analysis
2. Electrostatics
3. Solution of Electrostatic Problems
4. The Electrostatic Field in Dielectric Media
5. Microscopic Theory of Dielectrics
6. Electrostatic Energy
7. Electric Current
8. The Magnetic Field of Steady Currents
9. Magnetic Properties of Matter

## Repository layout

```
Notebook/
  main.tex            full book
  preview.tex         compile a single problem while writing
  preamble.tex        shared setup for main and preview
  milford.sty         all styling (minimal | rule | soft | classic)
  refs.bib            references
  problems/chNN/      one file per problem (pNN.tex)
  figures/chNN/       problem figures and TikZ drawings
  figures/sim/        simulation plots typeset by LaTeX (pgf backend)
Codes/
  EMG_T.py            shared numerical tools
  convertor.py        matplotlib settings that match the book's fonts and width
  *.ipynb             notebooks for the numerical sections
assets/               generated progress chart
update-readme.py      regenerates the Progress section
```

## Building the PDF

Requires a TeX Live installation with XeLaTeX and Biber, and the fonts *XB Niloofar* and *Times New Roman*.

```
cd Notebook
latexmk -xelatex main
```

or, step by step: `xelatex main` → `biber main` → `xelatex main` → `xelatex main`.

To work on one problem, set the `\input` line in `preview.tex` and compile that file instead.

## Simulations

The notebooks in `Codes/` save their plots to `Notebook/figures/sim/` with Matplotlib's
pgf backend, so the labels are typeset by XeLaTeX in the same font as the text.
Regenerating them requires XeLaTeX on the local machine.

## Disclaimer

This is an unofficial, independent solution set. It is not affiliated with or endorsed by
the authors or publishers of *Foundations of Electromagnetic Theory* (Reitz, Milford & Christy)
or of any translation of it.

- Problem statements are **not** reproduced. Each problem is identified by its number and a
  short summary of the given data and what is asked, written in our own words.
- Figures and tables from the book are not included. All figures here were drawn for this
  repository; where helpful, the book's figure or table number is cited instead.
- Copyright in the book and its translations belongs to their respective publishers.

If you are a rights holder and believe something here should be removed, please
[open an issue](../../issues) and it will be addressed promptly.

## Contributing

Corrections and new solutions are welcome. One rule:

- Do **not** copy problem statements, figures or tables from the book, its translations,
  or other textbooks and lecture notes. Use `\dade{...}` and `\khaste{...}` to summarize
  the data and the question in your own words, and draw figures yourself (TikZ preferred).

## License

- **Code** (`Codes/`, `update-readme.py`, build files): [MIT](LICENSE)
- **Written solutions, original figures and the compiled PDF**: [CC BY 4.0](LICENSE-CONTENT.md)

These licenses cover only original work in this repository. They do not cover the textbook,
its translations, or any material from other cited sources.