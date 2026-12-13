# A Legendre transform of a positive finite Fock-space partition spectrum.
# The thermodynamic constraint applies to the whole commensurate supercell.
function _periodic_log_ensemble(log_sectors, target, beta)
    all(isfinite, log_sectors) || return (; mu=NaN, logXi=NaN, mean_number=NaN)
    gaps = -diff(log_sectors) ./ beta
    lo, hi = minimum(gaps)-72/beta, maximum(gaps)+72/beta
    ns = 0:(length(log_sectors)-1)
    mu = lo/2 + hi/2
    logXi = mean_number = NaN
    for _ in 1:96
        mu = lo/2 + hi/2
        coordinates = log_sectors .+ (beta*mu) .* ns
        off = maximum(coordinates)
        weights = exp.(coordinates .- off)
        norm = sum(weights)
        logXi, mean_number = off + log(norm), dot(ns, weights)/norm
        abs(mean_number-target) <= 1e-12 && break
        if mean_number < target
            lo = mu
        else
            hi = mu
        end
    end
    return (; mu, logXi, mean_number)
end

function _periodic_sample_stats(phases, logs)
    offset = maximum(logs)
    if !isfinite(offset)
        return (; log_partition=NaN, log_magnitude=-Inf, sign_mean=0.0,
            relative_se=NaN, average_phase=NaN, magnitude_ess=0.0)
    end
    magnitudes = exp.(logs .- offset)
    samples = real.(phases) .* magnitudes
    average = mean(samples)
    relative_se = average > 0 ? std(samples; mean=average) / (sqrt(length(samples))*average) : NaN
    log_magnitude = log(abs(average)) + offset
    return (; log_partition=average > 0 ? log_magnitude : NaN, log_magnitude,
        sign_mean=sign(average), relative_se,
        average_phase=sum(samples)/sum(magnitudes), magnitude_ess=sum(magnitudes)^2/sum(abs2, magnitudes))
end

# Monte Carlo noise can make a charged coefficient negative even when its
# contribution near the number saddle is negligible. Keep the sign and
# locate a single root in a positive, locally convex grand partition.
function _periodic_signed_number_ensemble(logs, signs, target, beta)
    failure = (; mu=NaN, logXi=NaN, mean_number=NaN)
    positive = findall(>(0), signs)
    length(positive) >= 2 || return failure
    scales = -diff(logs[positive]) ./ diff(positive)
    nums = 0:(length(logs)-1)
    function moments(x)
        coordinates = logs .+ x .* nums
        offset = maximum(coordinates)
        weights = signs .* exp.(coordinates .- offset)
        mass = sum(weights)
        isfinite(mass) && mass > 0 || return nothing
        n = dot(nums, weights) / mass
        0 <= n <= last(nums) || return nothing
        dot((nums .- n).^2, weights) > 0 || return nothing
        return (; mu=x/beta, logXi=offset+log(mass), mean_number=n)
    end
    lo, hi = extrema(scales)
    probes = sort!(vcat(collect(range(lo-60, hi+60; length=257)), scales))
    bracket = nothing
    lower = nothing
    for x in unique!(probes)
        result = moments(x)
        if result === nothing
            lower = nothing
        elseif result.mean_number < target
            lower = x
        elseif lower !== nothing
            bracket === nothing || return failure
            bracket = (lower, x)
            lower = nothing
        end
    end
    bracket === nothing && return failure
    lo, hi = bracket
    result = failure
    for _ in 1:80
        midpoint = lo/2 + hi/2
        result = moments(midpoint)
        result === nothing && return failure
        abs(result.mean_number-target) <= 1e-12 && return result
        if result.mean_number < target
            lo = midpoint
        else
            hi = midpoint
        end
    end
    return abs(result.mean_number-target) <= 1e-9 ? result : failure
end

function _periodic_mean_number_stats(phases, logs, target, beta)
    n_sectors, paths = size(logs)
    sectors = [_periodic_sample_stats(view(phases, i, :), view(logs, i, :))
        for i in 1:n_sectors]
    log_sectors = [s.log_magnitude for s in sectors]
    signs = [s.sign_mean for s in sectors]
    nonpositive_sectors = count(<=(0), signs)
    ensemble = iszero(nonpositive_sectors) ?
        _periodic_log_ensemble(log_sectors, target, beta) :
        _periodic_signed_number_ensemble(log_sectors, signs, target, beta)
    if !isfinite(ensemble.logXi)
        return (; log_partition=NaN, relative_se=NaN, average_phase=NaN, magnitude_ess=0.0,
            ensemble.mu, ensemble.mean_number, nonpositive_sectors)
    end
    grand_logs = Vector{Float64}(undef, paths)
    grand_phases = Vector{ComplexF64}(undef, paths)
    powers = beta * ensemble.mu .* (0:n_sectors-1)
    coordinates = similar(log_sectors)
    for i in 1:paths
        coordinates .= view(logs, :, i) .+ powers
        offset = maximum(coordinates)
        weight = sum(view(phases, :, i) .* exp.(coordinates .- offset))
        grand_phases[i], grand_logs[i] = sign(weight), log(abs(weight)) + offset
    end
    return (; _periodic_sample_stats(grand_phases, grand_logs)..., ensemble.mu, ensemble.mean_number,
        nonpositive_sectors)
end
