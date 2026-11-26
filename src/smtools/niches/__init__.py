"""L1 tissue niches: adaptive lane bins, clustering, and label transfer.

    from smtools.niches import segment_l1, project_sections, Template
    segment_l1({sample: h5ad, ...}, out_dir, params)      # cluster + write L1_region_cluster
    project_sections(out_dir + "/template.npz", {new: h5ad}, out_prefix)   # label transfer

Modules: lanes (binning), consensus (lane votes -> raster bins), template (frozen
transform + template file), segment (L1 run), project (transfer), build (templates for
sections labelled outside segment_l1).
"""
from .build import template_from_reference, template_from_sections  # noqa: F401
from .project import project_sections  # noqa: F401
from .segment import segment_l1  # noqa: F401
from .template import Template, Transform  # noqa: F401
