# Resource accounting is separate from scientific status/count selections.
const _EXPERIMENT_SUPPORT_RECOVERY_COUNTS=("support_native_errors","support_candidate_fallbacks")
const _EXPERIMENT_SUPPORT_EVENT_FIELDS=("support_sequence","support_sequence_origin","phase","point_hash",
    "status","precision","backend","elapsed","native_error","native_error_code","native_error_stage",
    "native_model_status","native_diagnostic_reason","native_state_discarded","fallback_taken","fallback_backend")
const _EXPERIMENT_SUPPORT_ATTEMPT_FIELDS=("precision","backend","status","elapsed_seconds","candidate_seconds","error")
_experiment_support_count(value)=value isa Integer && !(value isa Bool) && value>=0

"""Sum actual-copy resource counts; partial evidence has a subtotal but no invented exact total."""
function _experiment_support_recovery_totals!(summary,copies)
    for name in _EXPERIMENT_SUPPORT_RECOVERY_COUNTS
        values=[_experiment_value(row,name) for row in copies]
        known=filter(_experiment_support_count,values)
        summary[name]=length(known)==length(values) && !isempty(values) ? sum(known) : nothing
        summary[name*"_known_total"]=sum(known;init=0)
        summary[name*"_available_copies"]=length(known)
        summary[name*"_unavailable_copies"]=length(values)-length(known)
    end
    summary
end

"""Compact error records only; successful support traces and candidate vectors are omitted."""
function _experiment_support_error_records(events;sequence_origin="support_calls_detail")
    records=Dict{String,Any}[]
    events===nothing && return records
    for (index,event) in enumerate(events)
        native_error=_experiment_field(event,"native_error")
        native_error isa AbstractString && !isempty(native_error) || continue
        record=Dict{String,Any}(name=>_experiment_json(_experiment_field(event,name))
            for name in _EXPERIMENT_SUPPORT_EVENT_FIELDS if _experiment_field(event,name)!==nothing)
        record["support_sequence"]=_experiment_field(event,"support_sequence",index)
        record["support_sequence_origin"]=_experiment_field(event,"support_sequence_origin",sequence_origin)
        attempts=_experiment_field(event,"support_fallback_attempts",Any[])
        attempts isa AbstractVector || (attempts=Any[])
        record["support_fallback_attempts"]=[Dict{String,Any}(name=>_experiment_json(_experiment_field(attempt,name))
            for name in _EXPERIMENT_SUPPORT_ATTEMPT_FIELDS if _experiment_field(attempt,name)!==nothing) for attempt in attempts]
        push!(records,record)
    end
    records
end
