function convolve(μ::Normal, ν::Normal)
    Normal(mean(μ) + mean(ν), hypot(std(μ), std(ν)))
end
