import{_ as a,o as n,c as i,a5 as p}from"./chunks/framework.DiJSCBM9.js";const l="/HarmonicBalance.jl/previews/PR585/assets/steady_state_sweep-3.DHhaDnlk.png",h="/HarmonicBalance.jl/previews/PR585/assets/steady_state_sweep-5.BOOgZ5LN.png",t="/HarmonicBalance.jl/previews/PR585/assets/steady_state_sweep-7.CyIKWFNs.png",e="/HarmonicBalance.jl/previews/PR585/assets/steady_state_sweep-9.wNJ1Ecza.png",k="/HarmonicBalance.jl/previews/PR585/assets/steady_state_sweep-13.CPBGJSfV.png",C=JSON.parse('{"title":"Steady state sweeps","description":"","frontmatter":{},"headers":[],"relativePath":"examples/steady_state_sweep.md","filePath":"examples/steady_state_sweep.md"}'),E={name:"examples/steady_state_sweep.md"};function r(d,s,g,c,y,F){return n(),i("div",null,[...s[0]||(s[0]=[p(`<h1 id="Steady-state-sweeps" tabindex="-1">Steady state sweeps <a class="header-anchor" href="#Steady-state-sweeps" aria-label="Permalink to &quot;Steady state sweeps {#Steady-state-sweeps}&quot;">​</a></h1><div class="language-julia vp-adaptive-theme"><button title="Copy Code" class="copy"></button><span class="lang">julia</span><pre class="shiki shiki-themes github-light github-dark vp-code" tabindex="0"><code><span class="line"><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">using</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;"> HarmonicBalance, HarmonicSteadyState, SteadyStateDiffEq, ModelingToolkit</span></span>
<span class="line"><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">using</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;"> BenchmarkTools, Plots, StaticArrays, LinearAlgebra</span></span>
<span class="line"><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">using</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;"> OrdinaryDiffEqRosenbrock, OrdinaryDiffEqTsit5</span></span>
<span class="line"><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">using</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;"> HarmonicBalance</span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">:</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;"> OrderedDict</span></span>
<span class="line"></span>
<span class="line"><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;">@variables</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;"> α ω ω0 F γ η t </span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;">x</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">(t);</span></span>
<span class="line"></span>
<span class="line"><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">diff_eq </span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">=</span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;"> DifferentialEquation</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">(</span></span>
<span class="line"><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;">    d</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">(x, t, </span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;">2</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">) </span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">+</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;"> ω0</span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">^</span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;">2</span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;"> *</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;"> x </span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">+</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;"> α </span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">*</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;"> x</span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">^</span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;">3</span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;"> +</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;"> γ </span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">*</span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;"> d</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">(x, t) </span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">+</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;"> η </span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">*</span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;"> d</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">(x, t) </span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">*</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;"> x</span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">^</span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;">2</span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;"> ~</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;"> F </span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">*</span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;"> cos</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">(ω </span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">*</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;"> t), x</span></span>
<span class="line"><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">)</span></span>
<span class="line"><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;">add_harmonic!</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">(diff_eq, x, ω)</span></span>
<span class="line"><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">harmonic_eq </span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">=</span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;"> get_harmonic_equations</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">(diff_eq)</span></span>
<span class="line"></span>
<span class="line"><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">fixed </span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">=</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;"> (ω0 </span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">=&gt;</span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;"> 1.0</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">, γ </span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">=&gt;</span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;"> 1e-2</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">, F </span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">=&gt;</span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;"> 0.02</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">, α </span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">=&gt;</span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;"> 1.0</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">, η </span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">=&gt;</span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;"> 0.3</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">)</span></span>
<span class="line"><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">ω_span </span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">=</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;"> (</span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;">0.8</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">, </span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;">1.3</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">);</span></span>
<span class="line"><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">ω_range </span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">=</span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;"> range</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">(ω_span</span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">...</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">, </span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;">201</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">);</span></span>
<span class="line"><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">varied </span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">=</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;"> ω </span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">=&gt;</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;"> ω_range</span></span>
<span class="line"></span>
<span class="line"><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">result_HB </span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">=</span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;"> get_steady_states</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">(harmonic_eq, varied, fixed)</span></span>
<span class="line"><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;">plot</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">(result_HB, </span><span style="--shiki-light:#032F62;--shiki-dark:#9ECBFF;">&quot;sqrt(u1^2+v1^2)&quot;</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">)</span></span></code></pre></div><p><img src="`+l+`" alt=""></p><h2 id="Steady-state-sweep-using-SteadyStateDiffEq.jl" tabindex="-1">Steady state sweep using <code>SteadyStateDiffEq.jl</code> <a class="header-anchor" href="#Steady-state-sweep-using-SteadyStateDiffEq.jl" aria-label="Permalink to &quot;Steady state sweep using \`SteadyStateDiffEq.jl\` {#Steady-state-sweep-using-SteadyStateDiffEq.jl}&quot;">​</a></h2><div class="language-julia vp-adaptive-theme"><button title="Copy Code" class="copy"></button><span class="lang">julia</span><pre class="shiki shiki-themes github-light github-dark vp-code" tabindex="0"><code><span class="line"><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">param </span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">=</span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;"> OrderedDict</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">(</span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;">merge</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">(</span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;">Dict</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">(fixed), </span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;">Dict</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">(ω </span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">=&gt;</span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;"> 1.1</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">)))</span></span>
<span class="line"><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">x0 </span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">=</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;"> [</span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;">0</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">, </span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;">0.0</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">];</span></span>
<span class="line"><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">sys </span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">=</span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;"> System</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">(harmonic_eq)</span></span>
<span class="line"><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">values </span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">=</span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;"> merge</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">(</span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;">Dict</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">(</span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;">unknowns</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">(sys) </span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">.=&gt;</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;"> x0), param)</span></span>
<span class="line"><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">prob_ss </span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">=</span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;"> SteadyStateProblem{false}</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">(</span></span>
<span class="line"><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">    sys, values; jac</span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">=</span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;">true</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">, u0_constructor</span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">=</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">x </span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">-&gt;</span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;"> SVector</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">(x</span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">...</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">)</span></span>
<span class="line"><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">)</span></span>
<span class="line"></span>
<span class="line"><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">varied </span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">=</span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;"> 6</span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;"> =&gt;</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;"> ω_range</span></span>
<span class="line"><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">result_ss </span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">=</span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;"> steady_state_sweep</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">(</span></span>
<span class="line"><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">    prob_ss, </span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;">DynamicSS</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">(</span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;">Rodas5</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">()); varied, abstol</span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">=</span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;">1e-5</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">, reltol</span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">=</span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;">1e-5</span></span>
<span class="line"><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">)</span></span>
<span class="line"></span>
<span class="line"><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;">plot</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">(result_HB, </span><span style="--shiki-light:#032F62;--shiki-dark:#9ECBFF;">&quot;sqrt(u1^2+v1^2)&quot;</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">)</span></span>
<span class="line"><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;">plot!</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">(ω_range, </span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;">norm</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">.(result_ss); c</span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">=</span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;">:gray</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">, ls</span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">=</span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;">:dash</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">)</span></span></code></pre></div><p><img src="`+h+`" alt=""></p><h2 id="Adiabatic-evolution" tabindex="-1">Adiabatic evolution <a class="header-anchor" href="#Adiabatic-evolution" aria-label="Permalink to &quot;Adiabatic evolution {#Adiabatic-evolution}&quot;">​</a></h2><div class="language-julia vp-adaptive-theme"><button title="Copy Code" class="copy"></button><span class="lang">julia</span><pre class="shiki shiki-themes github-light github-dark vp-code" tabindex="0"><code><span class="line"><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">timespan </span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">=</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;"> (</span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;">0.0</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">, </span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;">50_000</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">)</span></span>
<span class="line"><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">sweep </span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">=</span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;"> AdiabaticSweep</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">(ω </span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">=&gt;</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;"> (</span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;">0.8</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">, </span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;">1.3</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">), timespan) </span><span style="--shiki-light:#6A737D;--shiki-dark:#6A737D;"># linearly interpolate between two values at two times</span></span>
<span class="line"><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">ode_problem </span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">=</span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;"> ODEProblem</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">(harmonic_eq, fixed; u0</span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">=</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">[</span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;">0.01</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">; </span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;">0.0</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">], timespan, sweep)</span></span>
<span class="line"><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">time_soln </span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">=</span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;"> solve</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">(ode_problem, </span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;">Tsit5</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">(); saveat</span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">=</span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;">250</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">)</span></span>
<span class="line"></span>
<span class="line"><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;">plot</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">(result_HB, </span><span style="--shiki-light:#032F62;--shiki-dark:#9ECBFF;">&quot;sqrt(u1^2+v1^2)&quot;</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">)</span></span>
<span class="line"><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;">plot</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">(time_soln</span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">.</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">t, </span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;">norm</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">.(time_soln</span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">.</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">u))</span></span></code></pre></div><p><img src="`+t+`" alt=""></p><h2 id="using-follow_branch" tabindex="-1">using follow_branch <a class="header-anchor" href="#using-follow_branch" aria-label="Permalink to &quot;using follow_branch {#using-follow_branch}&quot;">​</a></h2><div class="language-julia vp-adaptive-theme"><button title="Copy Code" class="copy"></button><span class="lang">julia</span><pre class="shiki shiki-themes github-light github-dark vp-code" tabindex="0"><code><span class="line"><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">followed_branch, Ys </span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">=</span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;"> follow_branch</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">(</span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;">1</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">, result_HB; y</span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">=</span><span style="--shiki-light:#032F62;--shiki-dark:#9ECBFF;">&quot;√(u1^2+v1^2)&quot;</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">)</span></span>
<span class="line"><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">Y_followed_gr </span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">=</span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;"> real</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">.([</span></span>
<span class="line"><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">    Ys[param_idx][branch] </span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">for</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;"> (param_idx, branch) </span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">in</span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;"> enumerate</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">(followed_branch)</span></span>
<span class="line"><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">]);</span></span>
<span class="line"></span>
<span class="line"><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;">plot</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">(result_HB, </span><span style="--shiki-light:#032F62;--shiki-dark:#9ECBFF;">&quot;sqrt(u1^2+v1^2)&quot;</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">)</span></span>
<span class="line"><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;">plot!</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">(ω_range, Y_followed_gr; c</span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">=</span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;">:gray</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">, ls</span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">=</span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;">:dash</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">)</span></span></code></pre></div><p><img src="`+e+`" alt=""></p><h2 id="comparison" tabindex="-1">comparison <a class="header-anchor" href="#comparison" aria-label="Permalink to &quot;comparison {#comparison}&quot;">​</a></h2><div class="language-julia vp-adaptive-theme"><button title="Copy Code" class="copy"></button><span class="lang">julia</span><pre class="shiki shiki-themes github-light github-dark vp-code" tabindex="0"><code><span class="line"><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;">@btime</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;"> result_ss </span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">=</span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;"> steady_state_sweep</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">(</span></span>
<span class="line"><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">    prob_ss, </span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;">DynamicSS</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">(</span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;">Rodas5</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">()); varied, abstol</span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">=</span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;">1e-5</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">, reltol</span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">=</span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;">1e-5</span></span>
<span class="line"><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">)</span></span>
<span class="line"></span>
<span class="line"><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;">@btime</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;"> time_soln </span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">=</span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;"> solve</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">(ode_problem, </span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;">Tsit5</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">(); saveat</span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">=</span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;">250</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">)</span></span>
<span class="line"></span>
<span class="line"><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;">@btime</span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;"> begin</span></span>
<span class="line"><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">    followed_branch, Ys </span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">=</span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;"> follow_branch</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">(</span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;">1</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">, result_HB; y</span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">=</span><span style="--shiki-light:#032F62;--shiki-dark:#9ECBFF;">&quot;√(u1^2+v1^2)&quot;</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">)</span></span>
<span class="line"><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">    Y_followed_gr </span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">=</span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;"> real</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">.([</span></span>
<span class="line"><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">        Ys[param_idx][branch] </span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">for</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;"> (param_idx, branch) </span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">in</span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;"> enumerate</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">(followed_branch)</span></span>
<span class="line"><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">    ])</span></span>
<span class="line"><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">end</span></span></code></pre></div><div class="language- vp-adaptive-theme"><button title="Copy Code" class="copy"></button><span class="lang"></span><pre class="shiki shiki-themes github-light github-dark vp-code" tabindex="0"><code><span class="line"><span>201-element Vector{Float64}:</span></span>
<span class="line"><span> 0.05519114899138604</span></span>
<span class="line"><span> 0.05579997894640367</span></span>
<span class="line"><span> 0.05642407910800839</span></span>
<span class="line"><span> 0.05706400920350058</span></span>
<span class="line"><span> 0.05772035586647757</span></span>
<span class="line"><span> 0.05839373420669392</span></span>
<span class="line"><span> 0.059084789484837044</span></span>
<span class="line"><span> 0.05979419889977806</span></span>
<span class="line"><span> 0.060522673496394515</span></span>
<span class="line"><span> 0.061270960202621315</span></span>
<span class="line"><span> 0.06203984400497276</span></span>
<span class="line"><span> 0.062830150272391</span></span>
<span class="line"><span> 0.06364274723890066</span></span>
<span class="line"><span> 0.0644785486561949</span></span>
<span class="line"><span> 0.06533851662792119</span></span>
<span class="line"><span> 0.06622366463807673</span></span>
<span class="line"><span> 0.0671350607865417</span></span>
<span class="line"><span> 0.06807383124536093</span></span>
<span class="line"><span> 0.06904116394989879</span></span>
<span class="line"><span> 0.07003831253942118</span></span>
<span class="line"><span> 0.071066600561944</span></span>
<span class="line"><span> 0.0721274259583048</span></span>
<span class="line"><span> 0.07322226584027802</span></span>
<span class="line"><span> 0.07435268157710989</span></span>
<span class="line"><span> 0.07552032420398432</span></span>
<span class="line"><span> 0.07672694016454941</span></span>
<span class="line"><span> 0.07797437739756839</span></span>
<span class="line"><span> 0.07926459177486307</span></span>
<span class="line"><span> 0.08059965389375523</span></span>
<span class="line"><span> 0.08198175622194256</span></span>
<span class="line"><span> 0.08341322058584939</span></span>
<span class="line"><span> 0.08489650598461114</span></span>
<span class="line"><span> 0.08643421670053063</span></span>
<span class="line"><span> 0.0880291106625837</span></span>
<span class="line"><span> 0.08968410800172487</span></span>
<span class="line"><span> 0.09140229971467671</span></span>
<span class="line"><span> 0.09318695632576736</span></span>
<span class="line"><span> 0.09504153640332849</span></span>
<span class="line"><span> 0.09696969474723355</span></span>
<span class="line"><span> 0.09897529001630027</span></span>
<span class="line"><span> 0.10106239150751854</span></span>
<span class="line"><span> 0.10323528473244432</span></span>
<span class="line"><span> 0.10549847535888768</span></span>
<span class="line"><span> 0.10785669099785374</span></span>
<span class="line"><span> 0.11031488021682824</span></span>
<span class="line"><span> 0.11287820805209563</span></span>
<span class="line"><span> 0.1155520471773921</span></span>
<span class="line"><span> 0.1183419637682224</span></span>
<span class="line"><span> 0.12125369698749482</span></span>
<span class="line"><span> 0.12429313091878032</span></span>
<span class="line"><span> 0.12746625770233277</span></span>
<span class="line"><span> 0.13077913060419322</span></span>
<span class="line"><span> 0.13423780579298775</span></span>
<span class="line"><span> 0.1378482717393152</span></span>
<span class="line"><span> 0.14161636541868577</span></span>
<span class="line"><span> 0.1455476749207607</span></span>
<span class="line"><span> 0.1496474286709978</span></span>
<span class="line"><span> 0.1539203722712081</span></span>
<span class="line"><span> 0.15837063496018675</span></span>
<span class="line"><span> 0.1630015888545638</span></span>
<span class="line"><span> 0.1678157053880775</span></span>
<span class="line"><span> 0.17281441461886568</span></span>
<span class="line"><span> 0.177997974173943</span></span>
<span class="line"><span> 0.1833653553734705</span></span>
<span class="line"><span> 0.18891415434249872</span></span>
<span class="line"><span> 0.19464053551616395</span></span>
<span class="line"><span> 0.20053921377871559</span></span>
<span class="line"><span> 0.2066034795469771</span></span>
<span class="line"><span> 0.21282526853389108</span></span>
<span class="line"><span> 0.21919527494617713</span></span>
<span class="line"><span> 0.22570310381186764</span></span>
<span class="line"><span> 0.232337455367581</span></span>
<span class="line"><span> 0.23908633230259452</span></span>
<span class="line"><span> 0.2459372594058103</span></span>
<span class="line"><span> 0.2528775049043665</span></span>
<span class="line"><span> 0.2598942934805999</span></span>
<span class="line"><span> 0.26697500243740335</span></span>
<span class="line"><span> 0.2741073344936911</span></span>
<span class="line"><span> 0.2812794629420283</span></span>
<span class="line"><span> 0.2884801471196628</span></span>
<span class="line"><span> 0.2956988181191171</span></span>
<span class="line"><span> 0.3029256362582718</span></span>
<span class="line"><span> 0.3101515229819876</span></span>
<span class="line"><span> 0.31736817058197786</span></span>
<span class="line"><span> 0.3245680334486004</span></span>
<span class="line"><span> 0.33174430458296333</span></span>
<span class="line"><span> 0.33889088088400354</span></span>
<span class="line"><span> 0.3460023203629915</span></span>
<span class="line"><span> 0.3530737939951324</span></span>
<span class="line"><span> 0.3601010344479276</span></span>
<span class="line"><span> 0.3670802834664346</span></span>
<span class="line"><span> 0.3740082392708797</span></span>
<span class="line"><span> 0.38088200494529806</span></span>
<span class="line"><span> 0.3876990384718172</span></span>
<span class="line"><span> 0.3944571047926813</span></span>
<span class="line"><span> 0.40115423005618783</span></span>
<span class="line"><span> 0.40778865801607156</span></span>
<span class="line"><span> 0.4143588083978685</span></span>
<span class="line"><span> 0.42086323691109434</span></span>
<span class="line"><span> 0.4273005964627619</span></span>
<span class="line"><span> 0.43366959900515883</span></span>
<span class="line"><span> 0.4399689773169319</span></span>
<span class="line"><span> 0.4461974458571159</span></span>
<span class="line"><span> 0.4523536596287549</span></span>
<span class="line"><span> 0.45843616971766543</span></span>
<span class="line"><span> 0.4644433737982265</span></span>
<span class="line"><span> 0.4703734593707442</span></span>
<span class="line"><span> 0.47622433673639186</span></span>
<span class="line"><span> 0.4819935576041279</span></span>
<span class="line"><span> 0.48767821356325364</span></span>
<span class="line"><span> 0.49327480612020647</span></span>
<span class="line"><span> 0.4987790760334104</span></span>
<span class="line"><span> 0.5041857733045956</span></span>
<span class="line"><span> 0.5094883386002182</span></span>
<span class="line"><span> 0.5146784486395802</span></span>
<span class="line"><span> 0.5197453452713361</span></span>
<span class="line"><span> 0.5246748057987436</span></span>
<span class="line"><span> 0.5294474868382172</span></span>
<span class="line"><span> 0.5340361015399478</span></span>
<span class="line"><span> 0.5384002375274985</span></span>
<span class="line"><span> 0.5424758495391729</span></span>
<span class="line"><span> 0.5461507133475232</span></span>
<span class="line"><span> 0.5491927557910292</span></span>
<span class="line"><span> 0.550927443885112</span></span>
<span class="line"><span> 0.0882767404162906</span></span>
<span class="line"><span> 0.08605907590378667</span></span>
<span class="line"><span> 0.08395307001073792</span></span>
<span class="line"><span> 0.0819497962589659</span></span>
<span class="line"><span> 0.08004133268882427</span></span>
<span class="line"><span> 0.07822061484128189</span></span>
<span class="line"><span> 0.07648131514920317</span></span>
<span class="line"><span> 0.07481774315921642</span></span>
<span class="line"><span> 0.07322476234861638</span></span>
<span class="line"><span> 0.07169772028464028</span></span>
<span class="line"><span> 0.0702323896019425</span></span>
<span class="line"><span> 0.068824917820371</span></span>
<span class="line"><span> 0.0674717844392448</span></span>
<span class="line"><span> 0.06616976406139083</span></span>
<span class="line"><span> 0.0649158945452376</span></span>
<span class="line"><span> 0.06370744937429265</span></span>
<span class="line"><span> 0.06254191358347147</span></span>
<span class="line"><span> 0.06141696270065505</span></span>
<span class="line"><span> 0.06033044425669452</span></span>
<span class="line"><span> 0.059280361493246836</span></span>
<span class="line"><span> 0.05826485895937697</span></span>
<span class="line"><span> 0.057282209737895676</span></span>
<span class="line"><span> 0.05633080408331552</span></span>
<span class="line"><span> 0.0554091392869322</span></span>
<span class="line"><span> 0.05451581061231919</span></span>
<span class="line"><span> 0.053649503167583865</span></span>
<span class="line"><span> 0.05280898459996401</span></span>
<span class="line"><span> 0.0519930985144502</span></span>
<span class="line"><span> 0.051200758531667494</span></span>
<span class="line"><span> 0.05043094291168633</span></span>
<span class="line"><span> 0.049682689680128025</span></span>
<span class="line"><span> 0.048955092201175276</span></span>
<span class="line"><span> 0.04824729514913942</span></span>
<span class="line"><span> 0.04755849083625976</span></span>
<span class="line"><span> 0.04688791585959209</span></span>
<span class="line"><span> 0.04623484803430336</span></span>
<span class="line"><span> 0.04559860358454605</span></span>
<span class="line"><span> 0.04497853456642738</span></span>
<span class="line"><span> 0.04437402650049248</span></span>
<span class="line"><span> 0.04378449619366969</span></span>
<span class="line"><span> 0.04320938973283476</span></span>
<span class="line"><span> 0.04264818063408741</span></span>
<span class="line"><span> 0.04210036813352657</span></span>
<span class="line"><span> 0.041565475606807255</span></span>
<span class="line"><span> 0.04104304910607334</span></span>
<span class="line"><span> 0.04053265600402518</span></span>
<span class="line"><span> 0.04003388373590676</span></span>
<span class="line"><span> 0.03954633863110894</span></span>
<span class="line"><span> 0.03906964482689448</span></span>
<span class="line"><span> 0.03860344325747138</span></span>
<span class="line"><span> 0.03814739071228226</span></span>
<span class="line"><span> 0.037701158957951245</span></span>
<span class="line"><span> 0.03726443391884219</span></span>
<span class="line"><span> 0.03683691491164227</span></span>
<span class="line"><span> 0.0364183139297955</span></span>
<span class="line"><span> 0.036008354973982755</span></span>
<span class="line"><span> 0.035606773425176555</span></span>
<span class="line"><span> 0.03521331545710013</span></span>
<span class="line"><span> 0.03482773748519098</span></span>
<span class="line"><span> 0.03444980564941312</span></span>
<span class="line"><span> 0.03407929532848556</span></span>
<span class="line"><span> 0.033715990683292625</span></span>
<span class="line"><span> 0.033359684227425974</span></span>
<span class="line"><span> 0.0330101764229726</span></span>
<span class="line"><span> 0.03266727529981242</span></span>
<span class="line"><span> 0.03233079609682732</span></span>
<span class="line"><span> 0.03200056092354694</span></span>
<span class="line"><span> 0.03167639844087094</span></span>
<span class="line"><span> 0.031358143559610405</span></span>
<span class="line"><span> 0.031045637155686538</span></span>
<span class="line"><span> 0.030738725800911366</span></span>
<span class="line"><span> 0.03043726150835462</span></span>
<span class="line"><span> 0.03014110149137382</span></span>
<span class="line"><span> 0.02985010793545113</span></span>
<span class="line"><span> 0.029564147782042933</span></span>
<span class="line"><span> 0.02928309252370293</span></span>
<span class="line"><span> 0.029006818009793323</span></span></code></pre></div><p>Plotting them together gives:</p><div class="language-julia vp-adaptive-theme"><button title="Copy Code" class="copy"></button><span class="lang">julia</span><pre class="shiki shiki-themes github-light github-dark vp-code" tabindex="0"><code><span class="line"><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;">plot</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">(ω_range, </span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;">norm</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">.(result_ss))</span></span>
<span class="line"><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;">plot!</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">(ω_range, </span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;">norm</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">.(time_soln</span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">.</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">u))</span></span>
<span class="line"><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;">plot!</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">(ω_range, Y_followed_gr)</span></span></code></pre></div><p><img src="`+k+'" alt=""></p><hr><p><em>This page was generated using <a href="https://github.com/fredrikekre/Literate.jl" target="_blank" rel="noreferrer">Literate.jl</a>.</em></p>',20)])])}const u=a(E,[["render",r]]);export{C as __pageData,u as default};
