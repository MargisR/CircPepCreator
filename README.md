# CircPepCreator

[Open CircPepCreator](https://circpepcreator.margis.dev/) · [Surge mirror](https://circpepcreator-margis.surge.sh/)

Find candidate peptides spanning circular RNA back-splice junctions (BSJs). Sequence processing runs locally in Web Workers. For offline use, build the single-file dist/index.html (see Development) and open it in a modern browser. It embeds all scripts, styles and images.

## Workflow

1. Load a nucleotide FASTA containing one full circle per record in the 5′ to 3′ direction, with the BSJ between the last and first base. Use A, C, G, T or U.
2. Select a minimum length (at least five residues). Optionally exclude K or R at the BSJ. The filter examines only the lowercase junction markers.
3. Optionally select a protein FASTA. Generate peptides and download peptide and nucleotide ORF files linked by identical headers. Coordinates are one-based. ORFs include the stop codon.
4. With a proteome, exact contiguous matches are separated from unmatched candidates. Trypsin/P cleaves the unmatched peptides after K or R, including before P. A second screen removes fragments found in the reference. Download FASTA, CSV and PNG results for each available stage.

Translation starts at each AUG and ends at the first in-frame stop within one revolution. Two complete residues are required on each side of the BSJ. One lowercase residue marks a split codon, two mark a junction between codons. Preserve case when importing previously exported peptides for standalone digestion. Counts include repeated records. Predictions alone do not establish translation.

## Organization

- frontend/ contains index.html, styles.css, app.js and the institutional images in assets/.
- scripts/ contains the development server and the single-file bundler.
- tests/ contains the synthetic regression tests.

## Development

Edit the files in frontend/. No build step is needed during development: open frontend/index.html directly, or serve it at http://127.0.0.1:3010 with `python scripts/frontend.py`.

Run the synthetic regression tests with Node.js 24 using `node tests/bsj.cjs`.

`python scripts/bundle.py` inlines the stylesheet, script and images into one self-contained dist/index.html. That file is the offline download and the only file published.

## Deployment

GitHub Actions (.github/workflows/deploy.yml) tests every pull request. Each push to main is tested, bundled and published to [circpepcreator.margis.dev](https://circpepcreator.margis.dev/) (Vercel project circpepcreator) and [circpepcreator-margis.surge.sh](https://circpepcreator-margis.surge.sh/). The workflow then checks that both sites serve the new build. It needs the repository secrets SURGE_LOGIN, SURGE_TOKEN and VERCEL_TOKEN. The old circpepcreator.surge.sh belongs to another Surge account and is not updated.

## Authors

- Dr. Rogerio Margis — LGPP, UFRGS
- Dr. Geancarlo Zanatta — LABEC, UFRGS

## Project collaborators

- Dr. Nureyev Ferreira Rodrigues — Hospital de Clínicas de Porto Alegre (HCPA)
- Vitor Pinheiro Margis

Funding acknowledgments and logo credits are included in the application.
