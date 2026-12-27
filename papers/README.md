# What gets through a wormhole?

Four theoretical studies of wormholes that other physicists have written down, with the programs behind them. **[Read the article](index.html)** first. It needs no physics.

> **Status.** Hobby research, made with AI systems under the direction of a person who is not a trained physicist. Not peer reviewed. It gives no evidence that wormholes exist or could be built, and it does not claim that any result is new. If a number here differs from a published one, treat ours as the unchecked one.

| Paper | What it asks |
|---|---|
| [I. Signals and tides](01-Signals-and-tides.pdf) | How much of a pulse arrives by a deadline, and what a falling traveller feels |
| [II. Polar and axial scattering](02-Polar-scattering.pdf) | Whether two kinds of gravitational wave reflect alike |
| [III. Transmission and static fields](03-Transmission-and-static-fields.pdf) | How little gets through at low frequency, and what fixes a steady field |
| [IV. Stability, curvature and tides](04-Stability-curvature-and-tides.pdf) | Whether the outside of one mouth is stable, and what a moving throat does |

[All four in one PDF](Wormhole-spacetimes.pdf) · [Source versions](SOURCES.md)

Corrections are welcome. Please say which paper and equation you mean.

## Rerunning the calculations

You need Python 3.14. The first command uses only the standard library and checks that the files are intact. The rest need the packages in [requirements.txt](requirements.txt) and [requirements-optional.txt](requirements-optional.txt).

```sh
python -B -X utf8 -S verify.py
python -m pip install -r requirements.txt -r requirements-optional.txt
python -B -X utf8 reproduce.py --out replay
python -B -X utf8 reproduce.py --typeset-only --out typeset
python -B -X utf8 assemble.py --dir typeset
```

`reproduce.py` runs every calculation and writes the logs. `--article II` runs one paper. `--stdlib` runs only the exact integer and interval checks, with no packages. `--time-domain` adds a separate check of Paper I and needs a C++17 compiler. `--typeset-only` redraws the figures and rebuilds the papers.

`python verify.py --against replay` compares your logs with ours. The last few digits can differ between library versions and processors. The [reference versions](results/versions.txt) are recorded.

## Credits

The wormhole models and much of the groundwork belong to the physicists cited in each paper. The derivations, programs, figures and text were made by OpenAI Codex, GPT-6.3 Astra, Claude Fable 5.2, Claude Opus 5.6, Gemini Helium and Gemini Neon. Each paper, and the last page of the collected PDF, says which system did what.
