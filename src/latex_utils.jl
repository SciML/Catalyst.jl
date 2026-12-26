# SymLatexWrapper metadata type — controls LaTeX rendering of multi-character symbol names.
# Not exported by Symbolics, so we access it via option_to_metadata_type and wrap
# all usage behind accessor functions.
const _SymLatexWrapper = Symbolics.option_to_metadata_type(Val{:latexwrapper}())

"""
    _set_latex_wrapper(s, f)

Set the LaTeX wrapper function for the symbolic variable `s` to `f`.
"""
_set_latex_wrapper(s, f) = setmetadata(s, _SymLatexWrapper, f)
