"""
    body_derivatives(system, surfaces, reference, freestream; kwargs...)

Returns the derivatives of the body forces and moments with respect to the
freestream velocity components `(u, v, w)` and the angular velocity components
`(p, q, r)` in the body frame.

The derivatives are returned as two named tuples: `dCF, dCM`

Note that the derivatives with respect to the freestream variables of the panel
forces must have been previously computed and stored in `system`

# Arguments:
 - `system`: Object of type `System` which holds system properties
"""
function body_derivatives(system)

    CF, CM, dCF, dCM = body_forces_derivatives(system)

    fs = system.freestream[]

    # unpack derivatives
    (CF_a, CF_b, CF_p, CF_q, CF_r) = dCF
    (CM_a, CM_b, CM_p, CM_q, CM_r) = dCM

    # convert derivatives to be with respect to (u, v, w) instead of (alpha, beta)
    # freestream_velocity gives (u, v, w) = V*(cos(α)*cos(β), -sin(β), sin(α)*cos(β)),
    # so α = atan(w, u) and β = -asin(v/V), with V = sqrt(u² + v² + w²).
    # β therefore depends on w as well, through V.
    u, v, w = freestream_velocity(fs)
    u2, v2, w2 = u^2, v^2, w^2
    # a = atan(w, u)
    a_u = -w/(u2+w2)
    a_w = u/(u2+w2)
    # b = -asin(v/V)
    V2 = u2 + v2 + w2
    uw = sqrt(u2 + w2) # = V*cos(β) for |β| < π/2
    b_u = u*v/(V2*uw)
    b_v = -uw/V2
    b_w = v*w/(V2*uw)

    CF_u = CF_a*a_u + CF_b*b_u
    CF_v = CF_b*b_v
    CF_w = CF_a*a_w + CF_b*b_w

    CM_u = CM_a*a_u + CM_b*b_u
    CM_v = CM_b*b_v
    CM_w = CM_a*a_w + CM_b*b_w

    # pack up derivatives as named tuples
    dCF = (u=CF_u, v=CF_v, w=CF_w, p=CF_p, q=CF_q, r=CF_r)
    dCM = (u=CM_u, v=CM_v, w=CM_w, p=CM_p, q=CM_q, r=CM_r)

    return dCF, dCM
end

"""
    stability_derivatives(system)

Returns the derivatives of the body forces and moments in the stability frame
with respect to the freestream velocity components `(alpha, beta)` and the angular
velocity components `(p, q, r)` in the stability frame.

The derivatives are returned as two named tuples: `dCF, dCM`

Note that the derivatives with respect to the freestream variables of the panel
forces must have been previously computed and stored in `system`

# Arguments:
 - `system`: Object of type `System` which holds system properties
"""
function stability_derivatives(system)

    CFb, CMb, dCFb, dCMb = body_forces_derivatives(system)

    fs = system.freestream[]
    ref = system.reference[]
    reference_length = SVector(ref.b, ref.c, ref.b)

    # unpack derivatives
    (CFb_a, CFb_b, CFb_pb, CFb_qb, CFb_rb) = dCFb
    (CMb_a, CMb_b, CMb_pb, CMb_qb, CMb_rb) = dCMb

    # unscale
    CMb = CMb .* reference_length
    CMb_a = CMb_a .* reference_length
    CMb_b = CMb_b .* reference_length
    CMb_pb = CMb_pb .* reference_length
    CMb_qb = CMb_qb .* reference_length
    CMb_rb = CMb_rb .* reference_length

    # rotate forces/moments into the stability frame
    R, R_a = body_to_stability_alpha(fs)

    CFs = R * CFb
    CFs_a = R * CFb_a + R_a * CFb
    CFs_b = R * CFb_b
    CFs_pb = R * CFb_pb
    CFs_qb = R * CFb_qb
    CFs_rb = R * CFb_rb

    CMs = R * CMb
    CMs_a = R * CMb_a + R_a * CMb
    CMs_b = R * CMb_b
    CMs_pb = R * CMb_pb 
    CMs_qb = R * CMb_qb
    CMs_rb = R * CMb_rb

    # switch (p,q,r) derivatives to be wrt (p,q,r) of stability frame
    Ωb = fs.Omega # body p, q, r
    Ωs = R * Ωb # stability p, q, r

    # Ωb = R' * Ωs
    pb_ps, qb_ps, rb_ps = R[1,:]
    pb_qs, qb_qs, rb_qs = R[2,:]
    pb_rs, qb_rs, rb_rs = R[3,:]

    CFs_ps = CFs_pb*pb_ps + CFs_qb*qb_ps + CFs_rb*rb_ps
    CFs_qs = CFs_pb*pb_qs + CFs_qb*qb_qs + CFs_rb*rb_qs
    CFs_rs = CFs_pb*pb_rs + CFs_qb*qb_rs + CFs_rb*rb_rs

    CMs_ps = CMs_pb*pb_ps + CMs_qb*qb_ps + CMs_rb*rb_ps
    CMs_qs = CMs_pb*pb_qs + CMs_qb*qb_qs + CMs_rb*rb_qs
    CMs_rs = CMs_pb*pb_rs + CMs_qb*qb_rs + CMs_rb*rb_rs

    # assign outputs, and apply stability derivative normalizations
    pb_a, qb_a, rb_a = R_a' * Ωs
    CF_a = CFs_a + (CFs_pb * pb_a + CFs_qb * qb_a + CFs_rb * rb_a)
    CF_b = CFs_b
    CF_p = CFs_ps*2*ref.V/ref.b
    CF_q = CFs_qs*2*ref.V/ref.c
    CF_r = CFs_rs*2*ref.V/ref.b

    CM_a = (CMs_a + (CMs_pb * pb_a + CMs_qb * qb_a + CMs_rb * rb_a)) ./ reference_length
    CM_b = (CMs_b) ./ reference_length
    CM_p = (CMs_ps*2*ref.V/ref.b) ./ reference_length
    CM_q = (CMs_qs*2*ref.V/ref.c) ./ reference_length
    CM_r = (CMs_rs*2*ref.V/ref.b) ./ reference_length

    # pack up derivatives as named tuples
    dCF = (alpha=CF_a, beta=CF_b, p=CF_p, q=CF_q, r=CF_r)
    dCM = (alpha=CM_a, beta=CM_b, p=CM_p, q=CM_q, r=CM_r)

    return dCF, dCM
end
