# Part B. BAU vs SAF and recommendation

Draft 1 (2026-12-07). Numbers from Results_Advanced/numerical.dat and
report/tables.md (Tables 2 and 3). Advanced method throughout, contrails at the
G650ER cruise level (FL428) unless stated.

## B1. What changes with SAF

The airline flies a G650ER between Los Angeles and Mykonos twice a day, 730
flights a year with 11.4 passengers on board (19 seats, 60 % load factor). Each
flight burns 15.8 t of fuel in cruise, so the year adds up to 11 532 t of fuel,
36 442 t of CO2 and 90 t of NOx (Table 3).

The specification defines SAF by four changes: 5 % less NOx, 50 % fewer
non-volatile particles (nvPM), no sulphur and a fuel price twice as high. The
fuel burn and the combustion CO2 stay the same, and the specification gives no
life-cycle CO2 credit. My model follows each change except the sulphur: the
GEOS-Chem responses of set 2 react to NOx only, so I cannot credit SAF for the
sulphate it no longer forms. The air-quality benefit below is therefore a lower
bound.

## B2. Impacts, BAU against SAF

Table 3 lists every term and Figure 2 compares them. Under BAU, the airline causes 1.09 deaths per year
through surface ozone and PM2.5, 39.6 kt CO2eq of climate impact and 27.5 M USD
of damages. Air quality makes up 67 % of these damages. CO2 makes up 30 %,
NOx-driven climate effects 3 %, and contrails almost nothing at FL428 (Part A).

SAF reduces the damages by 0.96 M USD per year (3.5 %):

- air quality: 0.054 fewer deaths per year, worth 0.93 M USD, all from the 5 %
  NOx cut;
- climate: 156 t CO2eq less from NOx (0.04 M USD); CO2 unchanged;
- contrails: SAF halves the particle number, which would cut contrail forcing
  by about 40 % (Part A, Table 1), but at FL428 there is almost nothing left to
  cut.

The fuel bill doubles, from 9.0 to 18.0 M USD per year. Per passenger, SAF
costs 1 079 USD more per one-way flight and avoids 116 USD of damages.

## B3. Cost-benefit balance

Table 4 splits the balance into three terms. Under the specification, SAF
loses 8.0 M USD per year: the fuel surcharge (9.0 M USD) dwarfs the avoided
NOx and air-quality damages (0.96 M USD) and the contrail term is close to
zero. If the surcharge is charged to climate alone, each tonne of CO2eq avoided
costs about 57 000 USD, 250 times the social cost of carbon (226 USD per tonne,
US EPA 2023).

The life-cycle credit is the term that would change this. IATA (2026) puts the
typical life-cycle CO2 cut of SAF at around 80 %, varying with the feedstock
and pathway; I also test 50 % as a conservative case. With a
50 % credit SAF avoids another 4.1 M USD and the loss shrinks to 3.9 M USD; with
80 %, it avoids 6.6 M USD and the loss falls to 1.4 M USD. The abatement cost
then drops to 490 and 310 USD per tonne, still above the social cost of carbon.
SAF only breaks even with a 97 % life-cycle reduction, or, at 80 %, with a price
premium of 84 % instead of 100 %.

The cruise level shifts the picture more than any other assumption. If the
aircraft flew at FL362, two kilometres lower, SAF would
also avoid 4.8 M USD of contrail damages each year (Monte Carlo 5-95 %: 1.1 to
6.5 M USD; the reference value sits near the top because half of the draws
drop the humidity correction). The balance would reach -3.2 M USD under the specification and
turn positive with a 50 % life-cycle credit (+0.9 M USD). With the basic method,
whose contrail files do not respond to nvPM, the SAF balance stays at -8.0 M USD
whatever the altitude, although contrails then dominate the damages (61 % of
70.1 M USD).

## B4. Limits of the comparison

Three choices weigh on the result more than the rest.

- Valuation: I apply a US value of a statistical life (17 M USD) to every death
  worldwide, as in Tutorial 4, although most of the exposed population lives
  outside the United States; country-specific values would lower the air-quality
  damages, and with them
  the SAF benefit, which is mostly an air-quality benefit.
- Scope: the model covers cruise only. Take-off and landing emissions near Los
  Angeles and Mykonos would add local air-quality damages that SAF's lower nvPM
  and sulphur would reduce.
- Sulphur: the missing sulphate response understates the SAF benefit, but by
  how much I cannot say with the course data.

None of these turns a loss of 8 M USD into a gain without a large life-cycle
credit or a lower cruise level.

Two further points frame these dollars. First, they stay small next to the
fare. A G650ER charters for about 14 000 to 17 500 USD per flight hour (broker
quotes), so a 12-hour leg costs each of the 11.4 passengers about 14 700 to
18 400 USD, against 3 305 USD of damages (8 423 USD with the basic method).
Charging the damages in full would raise the fare by about a fifth.
Second, I add climate and air-quality dollars as if they were interchangeable.
For a decision maker they are not: the air-quality damages fall within a year,
mostly outside the United States, while the social cost of carbon discounts
damages spread over a century, and a regulator could weigh SAF against other
ways to buy the same health gain, such as NOx standards. Table 2 therefore
also gives deaths and CO2eq separately, and the recommendation does not rest on
the sum: SAF loses on each term alone.

## B5. Recommendation

I do not recommend switching the fleet to SAF on the terms of the
specification. At twice the price of kerosene it costs the airline 9.0 M USD a
year and avoids 1.0 M USD of damages, because the specification gives SAF no
CO2 benefit and the G650ER already cruises above the moist layers where
persistent contrails form. The airline's best climate
measure is one it already takes: it should keep cruising near FL430, and treat any request to fly lower, such as an assigned North Atlantic track,
as a climate cost, since at FL362 its contrails would add about 53 kt CO2eq a
year, more than its CO2. If the airline buys SAF, it should buy it for its
life-cycle CO2 benefit, from certified pathways above 80 % reduction, and judge
it as carbon abatement: at about 300 USD per tonne it still costs more than
the damage it avoids. I would revisit this advice if the
SAF premium falls below about 80 % or if operations push the aircraft below
about FL410, where persistent contrails return on a third of the flights.

## References to check

- US EPA (2023). Report on the social cost of greenhouse gases.
- Lee, D. S. et al. (2021). Atmos. Environ., Table 5: net NOx GWP100 = 114 per
  kg N, i.e. 114 x 14/46 = 34.7 per kg NO2 (checked 8 Dec 2026).
- Jerrett, M. et al. (2009). Long-term ozone exposure and mortality. NEJM.
- Tutorial 4 (2026) for the VSL update and concentration-response functions.
- IATA SAF page (checked 8 Dec 2026): "typically by around 80%"; 50 % kept as
  a conservative case.
- G650ER charter rates (checked 8 Dec 2026): Paramount 16 000 USD/h (G650ER),
  Air Charter Advisors 14 000-17 500 USD/h (G650).
