function Jutul.select_parameters!(parameters, aquifer::AbstractAnalyticalAquifer, model)
    for key in keys(aquifer.parameters)
        parameters[key] = AquiferParameter()
    end
end

function Jutul.default_parameter_values(data, model, ::AquiferParameter, key)
    return data[key]
end
