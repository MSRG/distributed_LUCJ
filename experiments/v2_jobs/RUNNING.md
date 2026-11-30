# Outstanding runs and where each copy is (updated 2026-11-30)

Each row is one result. A row is done when its JSON is on the laptop. Once that happens, cancel the other copies of that row, never before ([duplicate-cancel rule]).

## Needed for the main text

| Result | Copies (cluster job, memory, state on 11-30) |
|---|---|
| H26 cc-pVDZ 8e4 quebec LUCJ, 10 it, K15 | Fir 4694618 (1100G, pending) · Nibi 29120010 (1500G, pending) |
| H34 STO-3G 1e6 pittsburgh LUCJ, 10 it, K30 | Rorqual 25451945 (520G, 64 cores, running since 11-26, iteration 6 of 10 on 11-30, likely to hit the 7-day limit) · Nibi 29120011 (1000G, pending) · Fir 7361104 (192 cores, 740G, pending; full-node test of whether more cores finish it inside 7 days) |
| H34 cc-pVTZ 1e6 pittsburgh LUCJ, 10 it, K30 | Rorqual 25451949 (520G, running since 11-26) · Fir 6363959 (750G, running since 11-29) |

## SI Table S12 (20 iterations)

| Result | Copies |
|---|---|
| H34 STO-3G 1e6 aachen dLUCJ K25 | Nibi 28880560 (485G, running) · Rorqual 28127024 (1000G, pending) |
| H34 STO-3G 1e6 aachen dLUCJ K30 | Nibi 28880561 (520G, running) · Rorqual 27903764 (1000G, pending) |
| H34 cc-pVDZ 1e6 aachen dLUCJ K10 | Nibi 29117310 (520G, running) |
| H34 cc-pVDZ 1e6 aachen dLUCJ K15 | Nibi 29117311 (740G) · Rorqual 27903765 (740G), both pending |
| H34 cc-pVDZ 1e6 aachen dLUCJ K20 | Nibi 29117312 (1000G) · Rorqual 27903766 (1000G), both pending |
| H34 cc-pVDZ 1e6 aachen dLUCJ K25 | Rorqual 25430821 (740G, running since 11-26) |
| H34 cc-pVDZ 1e6 aachen dLUCJ K30 | Rorqual 25430822 (740G) · Nibi 29120014 (1500G), both pending |
| H34 cc-pVTZ 1e6 aachen dLUCJ K10 | Nibi 29117313 (520G) · Rorqual 27903767 (520G), both pending |
| H34 cc-pVTZ 1e6 aachen dLUCJ K15 | Rorqual 25430823 (740G) · Nibi 29120012 (1000G), both pending |
| H34 cc-pVTZ 1e6 aachen dLUCJ K30 | Nibi 29117314 (1500G, pending) |
| H42 {STO-3G, cc-pVDZ, cc-pVTZ} 1e6 pittsburgh LUCJ K25 | Nibi 28693649 / 28693655 / 28693659 (1200G, running since 11-26) |
| H42 {STO-3G, cc-pVDZ, cc-pVTZ} 1e6 pittsburgh LUCJ K30 | Nibi 28693651 / 28331391 / 28693661 (1200G, running since 11-26) |

## Classical references

| Result | Copies |
|---|---|
| DMRG M=2000, H34 STO-3G / cc-pVDZ / cc-pVTZ | Fir 6364491 / 6364492 / 6364493 (740G, running since 11-28) |
| HCI: 1e-5 H50 cc-pVDZ, 1e-6 H50 cc-pVDZ, 1e-6 H34 cc-pVTZ, 1e-5 icosacene, 1e-5 and 1e-6 henicosacene | Nibi 26614740/41/42/45/46/47 (6 TB, pending) |

Failed and not resubmitted: HCI 1e-6 H50 STO-3G (Nibi 26614739, OOM at 6 TB).

Memory lessons from 11-27 to 11-30: the H34 1e6 aachen 20-iteration runs died at 254 to 740G (OOM or bus error, both memory). The H26 cc-pVDZ quebec K15 run died at 700G. The H34 1e6 pittsburgh LUCJ K30 cc-pVTZ run died at 520G on Fir. The 1e6 runs take 3 to 7 days.

[duplicate-cancel rule]: never scancel a copy until the result is finished somewhere and pulled to the laptop.
