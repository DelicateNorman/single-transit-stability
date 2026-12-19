# Is silhouette recovery from a single transit Hölder stable?

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), proposers, 50% each including equal supervision and computational resources.

[Proof for review](proof.pdf) · [Text](proof.md) · [Research notes](log.md) · [Selected tool events](trace.jsonl)

The star has radius one. The center moves on the horizontal axis at unit speed. The whole opaque silhouette is above that axis. We fix a linear limb-darkening law and use continuous absolute photometry. The precise class is on p. 2. A theorem about a different class, an unknown orbit, finite samples or a locally straight limb would not automatically apply.

We give an argument for injectivity and a logarithmic modulus of continuity, and rule out every Hölder exponent above 4/7. Whether **any** positive exponent works uniformly with just the one measured sum is open here. The two-contributions estimate on p. 4 assumes more information.

![Contact geometry and a schematic set of perturbations](contacts.png)

## Reproduction

Run in this directory. Python 3.12.3 with NumPy 2.5.5, SciPy 1.18.1 and Matplotlib 3.11.2 was used.

```sh
python3 -B signals.py
python3 -B reverse.py
python3 -B figure.py
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=0.91in -V papersize:a4 -V fontsize=11pt -V colorlinks=true -V fontfamily=newtxtext
```

[signals.py](signals.py) writes [examples.json](examples.json) and prints [sampled results](check_output.txt). [reverse.py](reverse.py) independently integrates the chosen times with a different order of integration; see [comparison](reverse.txt). Quadrature tolerances are regression checks, not rigorous error enclosures. The sampling grid does not certify the maximum over time. [figure.py](figure.py) generates a schematic illustration, with the amplitudes exaggerated and oscillations suppressed. The PDF uses Pandoc, pdfLaTeX and [layout.tex](layout.tex).

Prepared using OpenAI Codex (gpt-6.3-astra xhigh). Original text, data and diagram CC BY 4.0. Code Apache-2.0. Third-party references retain their terms.
