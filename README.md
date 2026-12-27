# VIM buckling analysis of a pinned-pinned column

Supplementary code for the article by B. Sagindykov and Zh. Bimurat,
"Determining the critical buckling load of a pinned-pinned mine prop with
self-weight on a Winkler foundation using the variational iteration method"
(Part II).

## Files
- vim_hinged.py: shooting solution, VIM-1 and VIM-2
- run_all.py: reproduces Tables 1-4 and Figure 2

## Usage
    pip install -r requirements.txt
    python run_all.py

## Parameters
lambda = P l^2 / EI, mu = q l^3 / EI, kappa = k_w l^4 / EI

## Limitations
VIM-2 has no real root at some parameter values (shown as "-").
The steel tube example is illustrative, not field data.
