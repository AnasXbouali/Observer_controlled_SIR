using DifferentialEquations
using LinearAlgebra
using Random
using Plots
using LaTeXStrings
using Colors

default(fontfamily = "Computer Modern", framestyle = :box)

β       = 0.8
γ       = 0.2
S0      = 0.92
I0      = 0.04
Qbudget = 16.0
tf      = 100.0

Sh = γ / β

function ISTAR(θ̂1::Real, θ̂2::Real)
    Ih    = θ̂2 + θ̂1 - Sh - Sh * log(θ̂1 / Sh)
    Qcrit = (Ih - θ̂2) / (β * Sh * max(θ̂2, 1e-12))
    return Qbudget < Qcrit ? Ih / (1.0 + β * Sh * Qbudget) : θ̂2
end

Ibar = ISTAR(S0, I0)


safe_ = 1e-10
@inline incidence(S, I, u) = β * S * I * (1.0 - u)


function IDAG(Ŝ::Real, Î::Real, C::Real)
    Ssafe = max(Ŝ, safe_)
    Ih    = Î + Ssafe - Sh - Sh * log(Ssafe / Sh)
    return Ih / (1.0 + β * Sh * max(C, 0.0))
end

CONTROL_LAW = :u3     # :u3 (eq. 27) or :u3_tilde (eq. 30)

# exact (nonsmooth) forms
u3_exact(Ŝ, Î, Idag)       = (Ŝ ≤ Sh || Î < Idag) ? 0.0 : 1.0 - Sh / Ŝ
u3_tilde_exact(Ŝ, Î, Idag) = (Ŝ ≤ Sh || Î < Idag) ? 0.0 : 1.0 - (Sh / Ŝ) * (Idag / Î)
ft_control(Ŝ, Î, Idag) = CONTROL_LAW === :u3 ? u3_exact(Ŝ, Î, Idag) : u3_tilde_exact(Ŝ, Î, Idag)

# smooth (tanh-regularized) forms
ϵcontrol = 1e-6

@inline function sigmoid_stable(z, ϵ)
    r = z / ϵ
    if r <= -40.0
        return 0.0
    elseif r >= 40.0
        return 1.0
    else
        return 0.5 * (1.0 + tanh(r))
    end
end

function nsn_u3(Ŝ, Î, C)
    Ssafe = max(Ŝ, safe_)
    Idag  = IDAG(Ssafe, Î, C)
    σI = sigmoid_stable(Î - Idag, ϵcontrol)
    σS = sigmoid_stable(Ssafe - Sh, ϵcontrol)
    return clamp((1.0 - Sh / Ssafe) * σI * σS, 0.0, 1.0)
end

function nsn_u3_tilde(Ŝ, Î, C)
    Ssafe = max(Ŝ, safe_)
    Isafe = max(Î, safe_)
    Idag  = IDAG(Ssafe, Î, C)
    σI = sigmoid_stable(Î - Idag, ϵcontrol)
    σS = sigmoid_stable(Ssafe - Sh, ϵcontrol)
    return clamp((1.0 - Sh / Ssafe) * (Idag / Isafe) * σI * σS, 0.0, 1.0)
end

nsn_control(Ŝ, Î, C) = CONTROL_LAW === :u3 ? nsn_u3(Ŝ, Î, C) : nsn_u3_tilde(Ŝ, Î, C)





# Reference trajectory

tgrid = 0.0:0.05:tf

cb1 = ContinuousCallback((v, t, integrator) -> v[2] - Ibar, terminate!)
sol1 = solve(ODEProblem(
    (dv, v, p, t) -> begin
        y = β * v[1] * v[2]
        dv[1] = -y
        dv[2] =  y - γ * v[2]
        dv[3] =  0.0
    end,
    [S0, I0, Qbudget], (0.0, tf)),
    saveat = tgrid, callback = cb1, reltol = 1e-8, abstol = 1e-8)

cb2_C = ContinuousCallback((v, t, integrator) -> v[3],      terminate!)
cb2_S = ContinuousCallback((v, t, integrator) -> v[1] - Sh, nothing, terminate!)
cb2   = CallbackSet(cb2_C, cb2_S)
sol2 = solve(ODEProblem(
    (dv, v, p, t) -> begin
        S, I, C = v[1], v[2], v[3]
        u = 1.0 - Sh / S
        y = β * S * I
        dv[1] = -y * (1 - u)
        dv[2] =  y * (1 - u) - γ * I
        dv[3] = -u
    end,
    sol1.u[end], (sol1.t[end], tf)),
    saveat = tgrid, callback = cb2, reltol = 1e-8, abstol = 1e-8)

sol3 = solve(ODEProblem(
    (dv, v, p, t) -> begin
        y = β * v[1] * v[2]
        dv[1] = -y
        dv[2] =  y - γ * v[2]
        dv[3] =  0.0
    end,
    sol2.u[end], (sol2.t[end], tf)),
    saveat = tgrid, reltol = 1e-8, abstol = 1e-8)

t_ref = [sol1.t;    sol2.t[2:end]; sol3.t[2:end]]
S_ref = [sol1[1,:]; sol2[1,2:end]; sol3[1,2:end]]
I_ref = [sol1[2,:]; sol2[2,2:end]; sol3[2,2:end]]
C_ref = [sol1[3,:]; sol2[3,2:end]; sol3[3,2:end]]

n1 = length(sol1.t)
n2 = length(sol2.t) - 1
n3 = length(sol3.t) - 1
u_ref = [zeros(n1); 1.0 .- Sh ./ S_ref[n1+1:n1+n2]; zeros(n3)]





# Continuous-time EKF
R     = 1e-4
Qproc = Matrix(Diagonal([1e-2, 1e-2]))
P0    = Matrix(Diagonal([1e-2, 1e-2]))
Ŝ0, Î0 = 1.0, 0.0

meas_noise_amp = 0.1  #10% noise

const NOISE_W = (0.17, 0.41, 0.93, 2.13, 3.71, 7.29, 11.93, 19.07)
const NOISE_P = (0.00, 1.13, 2.47, 0.62, 4.01, 5.28, 1.97, 3.55)

@inline function meas_noise(t)
    s = 0.0
    @inbounds for k in eachindex(NOISE_W)
        s += sin(NOISE_W[k] * t + NOISE_P[k])
    end
    return meas_noise_amp * sqrt(2.0 / length(NOISE_W)) * s
end

plot(0:0.005:tf, meas_noise)   

function ekf_rhs!(dz, z, _, t)
    S, I, Ŝ, Î, C_hat = z[1], z[2], z[3], z[4], z[9]
    P = reshape(@view(z[5:8]), 2, 2)

    u_raw = nsn_control(Ŝ, Î, C_hat)
    u = C_hat > 0.0 ? u_raw : 0.0   

    h_true = incidence(S, I, u)

    dS = -h_true
    dI =  h_true - γ * I

    y = h_true * (1.0 + meas_noise(t))   # multiplicative measurement error

    S_eval = max(Ŝ, safe_)
    I_eval = max(Î, safe_)
    h_hat = incidence(S_eval, I_eval, u)
    innovation = y - h_hat

    A = [
        -β * I_eval * (1.0 - u)                    -β * S_eval * (1.0 - u);
         β * I_eval * (1.0 - u)   β * S_eval * (1.0 - u) - γ
    ]
    H = [ β * I_eval * (1.0 - u)  β * S_eval * (1.0 - u) ]

    K = (P * H') / R

    f_hat = [
        -β * S_eval * I_eval * (1.0 - u),
         β * S_eval * I_eval * (1.0 - u) - γ * I_eval
    ]
    d_hat = f_hat + vec(K) * innovation

    if Ŝ <= safe_ && d_hat[1] < 0.0
        d_hat[1] = 0.0
    end
    if Î <= 0.0 && d_hat[2] < 0.0
        d_hat[2] = 0.0
    end

    dP = A * P + P * A' - (P * H' * H * P) / R + Qproc

    dz[1] = dS
    dz[2] = dI
    dz[3] = d_hat[1]
    dz[4] = d_hat[2]
    dz[5:8] .= vec(dP)
    dz[9]   = -u
    return nothing
end

cb_budget_ekf = ContinuousCallback(
    (z, t, integrator) -> z[9],            
    integrator -> (integrator.u[9] = 0.0), 
)

z0_ekf = [S0, I0, Ŝ0, Î0, vec(P0)..., Qbudget]
prob_ekf = ODEProblem(ekf_rhs!, z0_ekf, (0.0, tf))
sol_ekf = solve(
    prob_ekf,
    AutoTsit5(Rosenbrock23());
    dt = 1e-4, dtmax = 5e-3, reltol = 1e-6, abstol = 1e-6,
    saveat = 0.05, maxiters = 10^6, callback = cb_budget_ekf,
)

println("EKF solver retcode: ", sol_ekf.retcode)

t_ekf    = sol_ekf.t
S_ekf    = [z[1] for z in sol_ekf.u]
I_ekf    = [z[2] for z in sol_ekf.u]
Shat_ekf = [z[3] for z in sol_ekf.u]
Ihat_ekf = [z[4] for z in sol_ekf.u]
C_ekf    = [z[9] for z in sol_ekf.u]
u_ekf    = ifelse.(C_ekf .> 0.0, nsn_control.(Shat_ekf, Ihat_ekf, C_ekf), 0.0)
e_S_ekf  = abs.(S_ekf .- Shat_ekf)
e_I_ekf  = abs.(I_ekf .- Ihat_ekf)

println("EKF max |S-Ŝ| = ", maximum(e_S_ekf))
println("EKF max |I-Î| = ", maximum(e_I_ekf))





# Finite-time DREM observer

λ_id  = 1e-4     
ρ_id  = 1e6      
α_id  = 0.3      
ε_id  = 1e-6     
Ŝ0_ft = 1.0
Î0_ft = 0.0

Y0 = β * S0 * I0

function sir_drem!(dv, v, p, t)
    egt = exp(-γ * t)

    Ŝ      = v[11] + v[3]
    Î      = v[4]  + egt * v[12]
    Î_dag  = IDAG(Ŝ, Î, v[13])

    u_raw = ft_control(Ŝ, Î, Î_dag)
    u = v[13] > 0.0 ? u_raw : 0.0   

    y = β * v[1] * v[2] * (1.0 - u)

    dv[1] = -y
    dv[2] =  y - γ * v[2]
    dv[3] = -y
    dv[4] = -γ * v[4] + y

    ψ1 = (1.0 - u) * β * v[4]
    ψ2 = (1.0 - u) * β * egt * v[3]
    z  = y - (1.0 - u) * (egt * Y0 + β * v[3] * v[4])

    dv[5]  = ψ1 * z  - λ_id * v[5]
    dv[6]  = ψ2 * z  - λ_id * v[6]
    dv[7]  = ψ1^2    - λ_id * v[7]
    dv[8]  = ψ1 * ψ2 - λ_id * v[8]
    dv[9]  = ψ2 * ψ1 - λ_id * v[9]
    dv[10] = ψ2^2    - λ_id * v[10]

    Δ  = v[7] * v[10] - v[8] * v[9]
    Y1 = v[10] * v[5] - v[8] * v[6]
    Y2 = -v[9] * v[5] + v[7] * v[6]

    dv[11] = ρ_id * Δ * (Y1 - Δ * v[11]) / (abs(Y1 - Δ * v[11])^(1 - α_id) + ε_id)
    dv[12] = ρ_id * Δ * (Y2 - Δ * v[12]) / (abs(Y2 - Δ * v[12])^(1 - α_id) + ε_id)
    dv[13] = -u
    return nothing
end

v0_ft = zeros(13)
v0_ft[1]  = S0
v0_ft[2]  = I0
v0_ft[11] = Ŝ0_ft
v0_ft[12] = Î0_ft
v0_ft[13] = Qbudget

cb_budget_ft = ContinuousCallback(
    (v, t, integrator) -> v[13],            
    integrator -> (integrator.u[13] = 0.0), 
)

prob_ft = ODEProblem(sir_drem!, v0_ft, (0.0, tf))
sol_ft = solve(prob_ft, RadauIIA5(autodiff = false),
               reltol = 1e-9, abstol = 1e-11, dtmax = 0.1,
               saveat = 0.05, maxiters = Int(1e7), callback = cb_budget_ft)

println("FT solver retcode: ", sol_ft.retcode)

t_ft    = sol_ft.t
S_ft    = sol_ft[1, :]
I_ft    = sol_ft[2, :]
C_ft    = sol_ft[13, :]
χ1_ft   = sol_ft[3, :]
χ2_ft   = sol_ft[4, :]
θ1hat_ft = sol_ft[11, :]
θ2hat_ft = sol_ft[12, :]

egt_v_ft = exp.(-γ .* t_ft)
Shat_ft  = θ1hat_ft .+ χ1_ft
Ihat_ft  = χ2_ft .+ egt_v_ft .* θ2hat_ft
Idag_ft  = IDAG.(Shat_ft, Ihat_ft, C_ft)
u_ft     = ifelse.(C_ft .> 0.0, ft_control.(Shat_ft, Ihat_ft, Idag_ft), 0.0)

e_S_ft = abs.(S_ft .- Shat_ft)
e_I_ft = abs.(I_ft .- Ihat_ft)

max_I_ft, idx_ft = findmax(I_ft)
println("FT max I(t) = ", max_I_ft, " at t = ", t_ft[idx_ft])
println("FT max |S-Ŝ| = ", maximum(e_S_ft))
println("FT max |I-Î| = ", maximum(e_I_ft))
println("FT budget used = ", 100 * (Qbudget - C_ft[end]) / Qbudget, " %")





# time spent above the peak threshold

function crossing_stats(tvec, Ivec, thresh)
    n = length(tvec)
    entry = findfirst(k -> Ivec[k] <= thresh && Ivec[k+1] > thresh, 1:n-1)
    entry === nothing && return (nothing, nothing, 0.0)
    interp(k) = tvec[k] + (thresh - Ivec[k]) * (tvec[k+1] - tvec[k]) / (Ivec[k+1] - Ivec[k])
    t_in = interp(entry)
    exitidx = findfirst(k -> k > entry && Ivec[k] >= thresh && Ivec[k+1] < thresh, 1:n-1)
    t_out = exitidx === nothing ? tvec[end] : interp(exitidx)
    return (t_in, t_out, t_out - t_in)
end

_, _, dt_ekf = crossing_stats(t_ekf, I_ekf, Ibar)
_, _, dt_ft  = crossing_stats(t_ft,  I_ft,  Ibar)
println("EKF: I(t) above Ibar for Δt ≈ ", dt_ekf)
println("FT : I(t) above Ibar for Δt ≈ ", dt_ft)





# comparison plots

COLOR_REF = :black
COLOR_EKF = RGB(0.14, 0.44, 0.64)
COLOR_FT  = RGB(0.75, 0.22, 0.17)
COLOR_SH  = RGB(0.15, 0.68, 0.38)

common = (
    guidefontsize  = 13,
    tickfontsize   = 10,
    legendfontsize = 12,
    framestyle     = :box,
    grid           = false,
    xticks         = 0:10:tf,
    xlims          = (0, tf),
    left_margin    = 0Plots.mm,
    right_margin   = 1Plots.mm,
    dpi            = 500,
)

pS = plot(
    t_ref,
    S_ref;
    lw = 3.0,
    color = COLOR_REF,
    label = L"S_{\mathrm{ref}}",
    legend = :topright,
    legend_column = 3,
    top_margin = 3Plots.mm,
    bottom_margin = 1Plots.mm,
    common...
)

plot!(
    pS,
    t_ekf,
    S_ekf;
    lw = 2.0,
    color = COLOR_EKF,
    ls = :solid,
    label = L"S_{\mathrm{EKF,true}}"
)

plot!(
    pS,
    t_ekf,
    Shat_ekf;
    lw = 2.0,
    color = COLOR_EKF,
    ls = :dot,
    label = L"\hat S_{\mathrm{EKF}}"
)

plot!(
    pS,
    t_ft,
    S_ft;
    lw = 2.0,
    color = COLOR_FT,
    ls = :solid,
    label = L"S_{\mathrm{FT,true}}"
)

plot!(
    pS,
    t_ft,
    Shat_ft;
    lw = 2.0,
    color = COLOR_FT,
    ls = :dot,
    label = L"\hat S_{\mathrm{FT}}"
)

hline!(
    pS,
    [Sh];
    lw = 1.2,
    color = COLOR_SH,
    ls = :dashdot,
    label = L"S_h"
)


pI = plot(
    t_ref,
    I_ref;
    lw = 3.0,
    color = COLOR_REF,
    label = L"I_{\mathrm{ref}}",
    legend = :topright,
    legend_column = 3,
    top_margin = 1Plots.mm,
    bottom_margin = 1Plots.mm,
    common...
)

plot!(
    pI,
    t_ekf,
    I_ekf;
    lw = 2.0,
    color = COLOR_EKF,
    ls = :solid,
    label = L"I_{\mathrm{EKF,true}}"
)

plot!(
    pI,
    t_ekf,
    Ihat_ekf;
    lw = 2.0,
    color = COLOR_EKF,
    ls = :dot,
    label = L"\hat I_{\mathrm{EKF}}"
)

plot!(
    pI,
    t_ft,
    I_ft;
    lw = 2.0,
    color = COLOR_FT,
    ls = :solid,
    label = L"I_{\mathrm{FT,true}}"
)

plot!(
    pI,
    t_ft,
    Ihat_ft;
    lw = 2.0,
    color = COLOR_FT,
    ls = :dot,
    label = L"\hat I_{\mathrm{FT}}"
)

plot!(
    pI,
    t_ft,
    [C_ft[k] > 0.0 ? Idag_ft[k] : NaN for k in eachindex(t_ft)];
    lw = 1.6,
    color = COLOR_FT,
    ls = :dash,
    label = L"I^{\dagger}(\hat I,\hat S,C)"
)



pU = plot(
    t_ref,
    u_ref;
    lw = 3.0,
    color = COLOR_REF,
    label = L"u_{\mathrm{ref}}",
    ylims = (-0.02, 1.02),
    legend = :topright,
    top_margin = 1Plots.mm,
    bottom_margin = 1Plots.mm,
    common...
)

plot!(
    pU,
    t_ekf,
    u_ekf;
    lw = 2.0,
    color = COLOR_EKF,
    ls = :solid,
    label = L"u_{\mathrm{EKF}}"
)

plot!(
    pU,
    t_ft,
    u_ft;
    lw = 2.0,
    color = COLOR_FT,
    ls = :solid,
    label = L"u_{\mathrm{FT}}"
)


pC = plot(
    t_ref,
    C_ref;
    lw = 3.0,
    color = COLOR_REF,
    label = L"C_{\mathrm{ref}}",
    xlabel = L"t",
    ylims = (-0.5, Qbudget + 1),
    legend = :topright,
    top_margin = 1Plots.mm,
    bottom_margin = 4Plots.mm,
    common...
)

plot!(
    pC,
    t_ekf,
    C_ekf;
    lw = 2.0,
    color = COLOR_EKF,
    ls = :solid,
    label = L"C_{\mathrm{EKF}}"
)

plot!(
    pC,
    t_ft,
    C_ft;
    lw = 2.0,
    color = COLOR_FT,
    ls = :solid,
    label = L"C_{\mathrm{FT}}"
)

hline!(
    pC,
    [0.0];
    lw = 1.0,
    color = :gray,
    ls = :dot,
    label = false
)


fig1 = plot(
    pS,
    pI,
    pU,
    pC;
    layout = @layout([
        a{0.25h}
        b{0.25h}
        c{0.25h}
        d{0.25h}
    ]),
    size = (750, 800)
)
display(fig1)

savefig(fig1, CONTROL_LAW === :u3 ? "comparison_u3.pdf" : "comparison_u3tilde.pdf")









