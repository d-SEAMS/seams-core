<!-- https://docs.dseams.info/api/struct_primitive_RingSearchBudget.md -->

# struct primitive::RingSearchBudget {#struct-primitive-ringsearchbudget}

maxSteps == 0 and maxRings == 0 do not stop the search. A positive budget throws std::length_error once that many visits or rings are reached, and the message names the limit.
