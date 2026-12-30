# Q-68 — warm finite coupled liquid + vapor pathway (LM01)
[Full experiment, evidence, reproducible code and limits](warm-coupled/README.md).

Actual Q63 local phase/finite gas solver combined with Q42 horizontal positive-pressure liquid mechanics and actual bounded Q46 warm viscosity. Gas access conditionally primes a dry receiver and liquid transport redissolves its finite retained salt; in wet receiver gas access instead relaxes the finite liquid pressure head. Both pathways cut/open factorial, solid blockage, unprimed control, refined timestep and actual Q42 overlap checked. No Kelvin/capillary front or unsupported concentrated donor coefficient, no measured geometry/rate, no Henry, no IX change.
