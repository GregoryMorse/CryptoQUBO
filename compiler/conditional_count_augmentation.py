"""Two free count cliques plus known templates,conditional on their XOR.

All unknown coefficient-mask and template choices are GF2-linear once the
two masks' difference is fixed. Selector projection is complete; individual
zero-selector kernel variants may still differ in integer labelability.
"""
from compiler.two_count_clique_linearization import cross_columns, clique, linear_family, selected_representatives


def family(rows, templates, target, difference, *, maximum_known=5):
    if not 0 <= maximum_known <= 8 or len(templates) > 13:
        raise ValueError('bounded13-template conditional augmentation required')
    width = len(rows)
    columns = [*cross_columns(rows, difference), *templates]
    solution = linear_family(columns, clique(rows, difference) ^ target)
    if solution is None:
        return None
    particular, kernel = solution
    representatives = selected_representatives(particular, kernel, width, maximum_projection_rank=13)
    usable = [w for w in representatives if (w >> width).bit_count() <= maximum_known]
    return dict(representatives=usable, complete_projected_selectors=True,
                zero_selector_kernel_variants_NOT_exhausted=True, kernel=kernel)
