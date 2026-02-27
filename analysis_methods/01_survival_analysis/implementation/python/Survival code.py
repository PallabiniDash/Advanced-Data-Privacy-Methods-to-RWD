import pandas as pd
import matplotlib.pyplot as plt
from lifelines import KaplanMeierFitter, CoxPHFitter

# ── Load Data ─────────────────────────────────────────────────────────────────
df = pd.read_csv('C:/RWE/cancer.csv')

# Fix 'missing' string in fac_ph_ecog column
df['fac_ph_ecog'] = pd.to_numeric(df['fac_ph_ecog'], errors='coerce')

# Drop rows where time or event is missing
df = df.dropna(subset=['time', 'event'])
df = df[df['time'] > 0]

print("Data Shape  :", df.shape)
print("Event Counts:\n", df['event'].value_counts())

# =============================================================================
# PLOT 1: KAPLAN-MEIER OVERALL SURVIVAL
# =============================================================================
kmf = KaplanMeierFitter()
kmf.fit(durations=df['time'], event_observed=df['event'], label='Overall Survival')

plt.figure(figsize=(10, 6))
kmf.plot_survival_function(ci_show=True, color='steelblue', linewidth=2)
plt.axhline(0.5, color='red', linestyle='--', alpha=0.7,
            label=f'Median Survival: {kmf.median_survival_time_:.0f} days')
plt.title('Kaplan-Meier Overall Survival Curve', fontsize=14, fontweight='bold')
plt.xlabel('Time (Days)', fontsize=12)
plt.ylabel('Survival Probability', fontsize=12)
plt.legend(fontsize=11)
plt.grid(True, alpha=0.3)
plt.tight_layout()
plt.savefig('km_overall.png', dpi=300)
plt.show()
print(f"Median Survival Time: {kmf.median_survival_time_:.0f} days")

# =============================================================================
# PLOT 2: KAPLAN-MEIER BY SEX
# =============================================================================
plt.figure(figsize=(10, 6))
kmf_sex = KaplanMeierFitter()

colors = {1: 'steelblue', 2: 'crimson'}
labels = {1: 'Male', 2: 'Female'}

for sex_val in sorted(df['fac_sex'].dropna().unique()):
    grp = df[df['fac_sex'] == sex_val]
    kmf_sex.fit(durations=grp['time'],
                event_observed=grp['event'],
                label=f"{labels.get(sex_val, sex_val)} (n={len(grp)})")
    kmf_sex.plot_survival_function(ci_show=True, linewidth=2,
                                    color=colors.get(sex_val, 'gray'))

plt.title('Kaplan-Meier Survival by Sex', fontsize=14, fontweight='bold')
plt.xlabel('Time (Days)', fontsize=12)
plt.ylabel('Survival Probability', fontsize=12)
plt.legend(fontsize=11)
plt.grid(True, alpha=0.3)
plt.tight_layout()
plt.savefig('km_by_sex.png', dpi=300)
plt.show()

# =============================================================================
# PLOT 3: KAPLAN-MEIER BY ECOG STATUS
# =============================================================================
plt.figure(figsize=(10, 6))
kmf_ecog = KaplanMeierFitter()
ecog_colors = {0: 'green', 1: 'steelblue', 2: 'orange', 3: 'crimson', 4: 'purple'}

for ecog_val in sorted(df['fac_ph_ecog'].dropna().unique()):
    grp = df[df['fac_ph_ecog'] == ecog_val]
    if len(grp) > 5:
        kmf_ecog.fit(durations=grp['time'],
                     event_observed=grp['event'],
                     label=f'ECOG {int(ecog_val)} (n={len(grp)})')
        kmf_ecog.plot_survival_function(ci_show=False, linewidth=2,
                                         color=ecog_colors.get(int(ecog_val), 'gray'))

plt.title('Kaplan-Meier Survival by ECOG Status', fontsize=14, fontweight='bold')
plt.xlabel('Time (Days)', fontsize=12)
plt.ylabel('Survival Probability', fontsize=12)
plt.legend(fontsize=11)
plt.grid(True, alpha=0.3)
plt.tight_layout()
plt.savefig('km_by_ecog.png', dpi=300)
plt.show()

# =============================================================================
# PLOT 4: COX PH MODEL
# =============================================================================
cox_df = df[['time', 'event', 'num_age', 'num_wt_loss',
             'num_ph_karno', 'num_pat_karno', 'fac_ph_ecog', 'fac_sex']].dropna()

cph = CoxPHFitter(penalizer=0.1)
cph.fit(cox_df, duration_col='time', event_col='event')

print("\n── Cox PH Model Summary ──────────────────────────────────")
cph.print_summary()
print(f"\nCox C-Index: {cph.concordance_index_:.4f}")

# Hazard Ratio Plot
plt.figure(figsize=(9, 6))
cph.plot(hazard_ratios=True)
plt.title('Cox PH Model - Hazard Ratios (95% CI)', fontsize=14, fontweight='bold')
plt.axvline(x=1, color='red', linestyle='--', alpha=0.7, label='HR=1 (No Effect)')
plt.xlabel('Hazard Ratio', fontsize=12)
plt.legend(fontsize=10)
plt.grid(True, alpha=0.3)
plt.tight_layout()
plt.savefig('cox_hazard_ratios.png', dpi=300)
plt.show()

# =============================================================================
# PLOT 5: COX PH BASELINE SURVIVAL CURVE
# =============================================================================
plt.figure(figsize=(10, 6))
cph.baseline_survival_.plot(color='steelblue', linewidth=2, label='Baseline Survival')
plt.title('Cox PH - Baseline Survival Function', fontsize=14, fontweight='bold')
plt.xlabel('Time (Days)', fontsize=12)
plt.ylabel('Survival Probability', fontsize=12)
plt.legend(fontsize=11)
plt.grid(True, alpha=0.3)
plt.tight_layout()
plt.savefig('cox_baseline_survival.png', dpi=300)
plt.show()

print("\n All plots saved:")
print("   km_overall.png")
print("   km_by_sex.png")
print("   km_by_ecog.png")
print("   cox_hazard_ratios.png")
print("   cox_baseline_survival.png")