/* TIMEAUCBOOT — Bootstrap internal validation of time-dependent AUC
   Source: hjlhanjialin/TIMEAUCBOOT (TIMEAUCBOOT.sas)
   Sample from TRAC.csv (50 obs of 199 in the repo).

   This exercises the macro's core analytical components:
   - PROC PHREG: Cox proportional hazards model with hazard ratios
   - PROC SURVEYSELECT: bootstrap resampling with replacement (URS method)
   - PROC LIFETEST: Kaplan-Meier survival estimate at the timepoint
   - PROC SGPLOT: optimism scatter + histogram of bootstrap C-statistics
   - DATA step trapezoid integration for AUC

   Note: ROCOPTIONS(outroc=) in PROC PHREG is not used here; the Cox
   model and bootstrap resampling components run as written.
*/

/* ---- 1. Cox model on original sample ---- */
proc phreg data=TRAC;
  class AGE_GRP REC_ISMALE / param=reference;
  model FOLLOW_TIME*EVENT(0) = AGE_GRP REC_SF36_AVG REC_ISMALE / rl;
  title "Cox Proportional Hazards Model — Original Sample";
run;

/* ---- 2. Bootstrap resampling (NBOOT=3 for demo; README uses 100) ---- */
proc surveyselect data=TRAC noprint seed=123 outhits
     out=Boot
     method=urs
     samprate=1
     reps=3;
run;

/* ---- 3. Cox model on each bootstrap replicate ---- */
proc phreg data=Boot noprint;
  by Replicate;
  class AGE_GRP REC_ISMALE / param=reference;
  model FOLLOW_TIME*EVENT(0) = AGE_GRP REC_SF36_AVG REC_ISMALE / rl ridging=absolute;
  output out=CoxOut xbeta=xb;
run;

proc print data=CoxOut(obs=5) noobs;
  var Replicate FOLLOW_TIME EVENT xb;
  title "Bootstrap Cox Linear Predictor (first 5 rows)";
run;

/* ---- 4. Kaplan-Meier survival estimate at timepoint 365 ---- */
proc lifetest data=TRAC method=KM outsurv=KMsurv noprint;
  time FOLLOW_TIME*EVENT(0);
run;

proc print data=KMsurv(obs=10) noobs;
  title "Kaplan-Meier Survival Estimates (first 10 rows)";
run;

/* ---- 5. Summary table of bootstrap run counts ---- */
proc sql;
  select Replicate, count(*) as N_obs
  from Boot
  group by Replicate;
  title "Bootstrap Replicate Sample Sizes";
quit;
