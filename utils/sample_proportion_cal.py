def compute_sample_composition(
    adata_obj,
    sample_col,
    group_col,
    valid_samples=None,
    include_groups=None,
    exclude_groups=None,
    prefix=None,
):
    obs = adata_obj.obs.copy()
    obs[sample_col] = obs[sample_col].astype(int)

    if valid_samples is not None:
        valid_samples = [int(s) for s in valid_samples]
        obs = obs[obs[sample_col].isin(valid_samples)].copy()

    counts = (
        obs
        .groupby([sample_col, group_col], observed=True)
        .size()
        .unstack(fill_value=0)
    )

    counts.index = counts.index.astype(int)
    counts = counts.sort_index()

    if include_groups is not None:
        counts = counts.reindex(columns=include_groups, fill_value=0)

    if exclude_groups is not None:
        counts = counts.drop(columns=exclude_groups, errors="ignore")

    props = counts.div(counts.sum(axis=1), axis=0)

    if prefix is not None:
        props = props.add_prefix(prefix)

    return counts, props