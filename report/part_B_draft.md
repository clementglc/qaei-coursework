# Part B. BAU vs SAF and recommendation

Draft 1 (2026-12-07). Numbers from Results_Advanced/numerical.dat and
report/tables.md (Tables 2 and 3). Advanced method throughout, contrails at the
G650ER cruise level (FL428) unless stated.

## B1. What changes with SAF

The airline operates a G650ER between Los Angeles and Mykonos twice a day,
which gives 730 flights per year with 11.4 passengers on board (19 seats, 60 %
load factor). Each flight burns 15.8 t of fuel in cruise, so over one year this
is 11 532 t of fuel, 36 442 t of CO2 and 90 t of NOx (Table 3).

In the specification, SAF has four differences with kerosene: 5 % less NOx,
50 % fewer non-volatile particles (nvPM), no sulphur, and a fuel price twice as
high. The fuel burn and the combustion CO2 do not change, and no life-cycle CO2
credit is given. My model includes all of these changes except the sulphur,
because the GEOS-Chem responses of set 2 only depend on NOx. The air-quality
benefit of SAF calculated below is therefore a lower bound.

## B2. Impacts, BAU against SAF

Table 3 gives all the terms and Figure 2 compares them. In the BAU case, the
airline causes 1.09 deaths per year through surface ozone and PM2.5, 39.6 kt
CO2eq of climate impact and 27.5 M USD of damages. Air quality represents 67 %
of these damages, CO2 30 %, the climate effect of NOx 3 %, and contrails almost
nothing at FL428 (Part A).

With SAF, the damages go down by 0.96 M USD per year (3.5 %):

- air quality: 0.054 fewer deaths per year, worth 0.93 M USD, all due to the
  5 % reduction in NOx;
- climate: 156 t CO2eq less from NOx (0.04 M USD), and no change in CO2;
- contrails: halving the particle number would reduce the contrail forcing by
  about 40 % (Part A, Table 1), but at FL428 there are almost no contrails left.

The fuel bill doubles, from 9.0 to 18.0 M USD per year. For each passenger,
SAF costs 1 079 USD more per one-way flight and avoids 116 USD of damages.

## B3. Cost-benefit balance

Table 4 splits the balance into three terms. Under the specification, SAF
loses 8.0 M USD per year, because the fuel surcharge (9.0 M USD) is much larger
than the avoided NOx and air-quality damages (0.96 M USD), and the contrail term
is close to zero. If the whole surcharge is attributed to the climate benefit
only, each tonne of CO2eq avoided costs about 57 000 USD, which is 250 times
the social cost of carbon (226 USD per tonne, as given in the specification).

The result would change if a life-cycle credit was included. According to IATA
(2026), SAF typically reduces life-cycle CO2 by around 80 %, depending on the
feedstock and pathway, and I also tested 50 % as a more conservative value. With
a 50 % credit, SAF avoids another 4.1 M USD and the loss goes down to 3.9 M USD.
With 80 %, it avoids 6.6 M USD and the loss is 1.4 M USD. The abatement cost is
then 490 and 310 USD per tonne, which is still above the social cost of carbon.
SAF only breaks even with a 97 % life-cycle reduction, or with an 80 %
reduction and a price premium of 84 % instead of 100 %.

The cruise level has more effect on the result than any other assumption. If
the aircraft flew at FL362, two kilometres lower, SAF would also avoid 4.8 M
USD of contrail damages per year (Monte Carlo 5-95 %: 1.1 to 6.5 M USD; the
reference value is near the top of this range because half of the draws have
no humidity correction). The balance would then be -3.2 M USD under the
specification, and +0.9 M USD with a 50 % life-cycle credit. With the basic
method, the contrail files do not depend on nvPM, so the SAF balance stays at
-8.0 M USD at any altitude, even though contrails are then the largest part of
the damages (61 % of 70.1 M USD).

## B4. Limits of the comparison

Three assumptions have the largest effect on the result:

- Valuation: I used a US value of a statistical life (17 M USD) for every death
  worldwide, as in Tutorial 4, although most of the exposed population lives
  outside the United States. Country-specific values would reduce the
  air-quality damages, and therefore the SAF benefit, which comes mostly from
  air quality.
- Scope: only the cruise phase is modelled. Take-off and landing emissions near
  Los Angeles and Mykonos would add local air-quality damages, which SAF would
  reduce through lower nvPM and sulphur.
- Sulphur: since the sulphate response is missing, the SAF benefit is
  underestimated, but I cannot quantify by how much with the course data.

None of these would turn the 8 M USD loss into a gain without a large
life-cycle credit or a lower cruise level.

Two other points are worth noting. First, the damages are small compared with
the price of the flight. A G650ER charter costs about 14 000 to 17 500 USD per
flight hour (broker quotes), so a 12-hour flight costs about 14 700 to 18 400
USD per passenger, compared with 3 305 USD of damages (8 423 USD with the basic
method). Charging the full damages would increase the fare by about 20 %.
Second, I added climate and air-quality damages together as if they were
equivalent, which is questionable for a decision maker. Air-quality damages
happen within a year and mostly outside the United States, whereas the social
cost of carbon discounts damages over a century, and the same health benefit
could be obtained in other ways, for example with stricter NOx standards. This
is why Table 2 also gives deaths and CO2eq separately. The recommendation does
not depend on the sum, as SAF is not worth it on either term alone.

## B5. Recommendation

I do not recommend that the airline switches to SAF under the conditions of the
specification. At twice the price of kerosene, it would cost 9.0 M USD per year
and avoid only 1.0 M USD of damages, because the specification gives SAF no CO2
benefit and the G650ER already cruises above the humid layers where persistent
contrails form. The most useful climate measure for the airline is to keep
cruising near FL430, and to consider any request to fly lower (for example an
assigned North Atlantic track) as a climate cost, since at FL362 its contrails
would add about 53 kt CO2eq per year, which is more than its CO2. If the
airline still wants to buy SAF, it should do so for the life-cycle CO2 benefit,
choose certified pathways with more than 80 % reduction, and compare it with
other ways of reducing carbon, since at about 300 USD per tonne it still costs
more than the damage it avoids. This recommendation should be reviewed if the
SAF price premium falls below about 80 %, or if the aircraft has to fly below
about FL410, where persistent contrails appear on a third of the flights.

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
