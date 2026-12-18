# Streamline plotting

- Compute every plotted streamfunction by directly calling MATLAB's `model_and_dependencies/comp_streamfun.m` on saved simulation fluxes and grid data.
- Python may render streamfunctions exported by that MATLAB call. Do not translate, reimplement, or fall back to streamfunction integration in Python.
- Record the MATLAB function path, source hash, saved-state hash and flow timestamp with exported streamfunctions. Verify this provenance before plotting.
- Keep streamlines in dry shell ice and use equally spaced streamfunction contour values, following the existing manuscript masking convention.
- For videos, use one fixed, uniformly spaced set of raw streamfunction contour values for all frames. Do not renormalize streamfunction separately in each frame.
- Perform plotting and streamfunction exports from saved data without advancing or interrupting running simulations.
