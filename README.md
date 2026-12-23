# Portfolio_Ops

  Loan math and statistical tests written as plain Postgres functions, so the analysis runs where the data already lives. Run a file once, then call the function from SQL.

  | Folder | What it does |
  |---|---|
  | `Amortization/` | Payment, balance, principal and interest for a fixed-rate loan at any month |
  | `KS Testing/` | Do two groups come from the same distribution? |
  | `ChiSqr/` | Are two categorical fields related? |
  | `gini_auc/` | How well does one number separate a bad outcome from a good one? |
  | `ADF/` | Is a time series stationary? |
  | `granger_test/` | Does one series help predict another? |
  | `Date Dims/` | Calendar table for joining time series |

  ## Example

  Balance after 3 years on a $250,000, 30-year mortgage at 6.5%:

      select public.balance_at(250000, 0.065, 360, 36);

  ## Install

  1. Run `gini_auc/gini_auc_test.sql` first. It creates helpers the other tests use.
  2. For ADF and Granger, run `ols_fit.sql`, `f_sf.sql` and `f_critical.sql` next.
  3. Run whichever other files you need. `ks_test` requires the `plpython3u` extension.

  I use these in my writing at [Append Only](https://theappendonly.substack.com).
