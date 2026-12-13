# Only the direct path defers its scalar offset. The other samplers
# include it in log weights before combining sectors.
function _periodic_trace_result(phases, logs, sector, electrons, cells, bf,
    P, n_paths, seed, stabilized; scalar=0.0)
    stats = if sector === nothing
        _periodic_mean_number_stats(phases, logs, electrons*cells, bf)
    else
        (; _periodic_sample_stats(vec(phases), vec(logs))..., mu=NaN, mean_number=sum(sector),
            nonpositive_sectors=0)
    end
    logZ = stats.log_partition - bf*scalar
    legendre = sector === nothing ? stats.mu*electrons : 0.0
    return (; beta=bf, free_energy=legendre-logZ/(bf*cells),
        free_energy_se=stats.relative_se/(bf*cells), logZ, stats.mu,
        mean_electrons=stats.mean_number/cells, stats.average_phase, stats.magnitude_ess,
        stats.nonpositive_sectors, stabilized, slices=P, n_paths, seed, observations=size(logs, 2))
end
