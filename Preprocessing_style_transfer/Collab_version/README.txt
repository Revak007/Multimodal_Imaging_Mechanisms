To-do: Edit save_spot_attn_adata.py to make it cleaner/logical comments and modularized -> this used to be make_cell_type_dataframe,..
..which still has same functionality but the focus is that it identifies which spots are 1) in top % attn regions, and 2) in patt region(s)

- Then save_spot_attn_adata saved this as adata obj with .X as gene exp but with top attn, pattern, and high attn (both patt and top attn)...
..variables resp