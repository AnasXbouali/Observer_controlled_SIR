---

# Paper title : Observer synthesis and peak reduction for the SIR model with output feedback under budget-constrained interventions

## Authors

Anas Bouali, Denis Efimov, Radoslaw Patelski, Alain Rapaport, and Rosane Ushirobira

---

## Abstract

This paper investigates the problem of minimizing the epidemic peak in the SIR model when measuring only the incidence rate (i.e., new infected cases). Typically, coupling optimal control with an observer requires a “fast” observer to achieve good sub-optimality. This is the reason why we propose an observer with finite convergence for the SIR model. We then use this estimator coupled with optimal feedback to minimize the epidemic peak. We consider several optimal synthesis, and show that the effective budget consumption of this coupling can vary significantly, depending on the choice of the synthesis.

---

## Repository Description

This repository contains simulation notebooks and implementations of several **Null–Singular–Null (NSN)** feedback control strategies and their modified versions for epidemic peak reduction under budget-constrained interventions in the SIR model.

We present two main examples:

* Standard NSN feedback controls
* Modified NSN feedback controls

---

## 1. Standard NSN Feedback Controls

### Control u1

$$
u_{1}(\hat I,\hat S, \hat\theta_1, \hat\theta_2):=
\begin{cases}
1-\dfrac{S_h}{\hat S}, & \text{if } \hat I \geq I^*(\hat\theta_1, \hat\theta_2,Q) \text{ and } \hat S>S_h,\\
0, & \text{otherwise}.
\end{cases}
$$

### Control u2

$$
u_{2}(\hat I,\hat S):=
\begin{cases}
1-\dfrac{S_h}{\hat S}, & \text{if } \hat I \geq I_l \text{ and } \hat S>S_h,\\
0, & \text{otherwise}.
\end{cases}
$$


with $I_l = \frac{1-S_h + S_h \log(S_h)}{1+Q\beta S_h}$

### Control u3

$$
u_3(\hat S, \hat I, C) :=
\begin{cases}
1 - \dfrac{S_h}{\hat{S}}, & \text{if } \hat{I} \geq \dfrac{\hat S + \hat I - S_h - S_h \ln \dfrac{\hat S}{S_h}}{1 + \beta S_h C}, \quad \hat{S} > S_h,\\
0, & \text{otherwise}.
\end{cases}
$$


---

## 2. Modified NSN Feedback Controls

### Modified Control u1

$$
\tilde u_{1}(\hat I,\hat S, \hat\theta_1, \hat\theta_2):=
\begin{cases}
1-\dfrac{S_h }{\hat S}\dfrac{I^{\ast}(\hat\theta_1, \hat\theta_2,Q)}{\hat I}, & \text{if } \hat I \geq I^*(\hat\theta_1, \hat\theta_2,Q) \text{ and } \hat S>S_h,\\
0, & \text{otherwise}.
\end{cases}
$$

### Modified Control u2

$$
\tilde u_{2}(\hat I,\hat S):=
\begin{cases}
1-\dfrac{S_h}{\hat S}\dfrac{I_l}{\hat I}, & \text{if } \hat I \geq I_l \text{ and } \hat S > S_h,\\
0, & \text{otherwise}.
\end{cases}
$$

### Modified Control u3

$$
\tilde u_3(\hat S, \hat I, C) :=
\begin{cases}
1-\dfrac{S_h}{\hat S}\dfrac{1}{\hat I}
\left(
\dfrac{\hat S + \hat I - S_h - S_h \ln \dfrac{\hat S}{S_h}}
{1 + \beta S_h C}
\right),
\\
\text{if } \hat I \geq
\dfrac{\hat S + \hat I - S_h - S_h \ln \dfrac{\hat S}{S_h}}
{1 + \beta S_h C}
\text{ and } \hat S > S_h,
\\
0, \quad \text{otherwise}.
\end{cases}
$$


---

## Repository Files

The repository contains the following simulation notebooks:

* `u1_feedback.ipynb` — Simulation for control u1
* `u2_feedback.ipynb` — Simulation for control u2
* `u3_feedback.ipynb` — Simulation for control u3
