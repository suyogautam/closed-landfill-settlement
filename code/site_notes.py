# Landfills that still receive waste. They are left out of all results.
OPEN = {
 "53": "inert waste still accepted (CalRecycle)",
 "636": "active construction waste landfill (City of Wichita; Sedgwick County)",
 "653": "construction waste cells built over the closed landfill (KDHE permit)",
 "1167": "construction waste landfill still run at the same address (WM; Ohio EPA letter 2024)",
 "1239": "listed as open every day (Klamath County)",
 "1406": "open to the public (McMinn County)",
 "1537": "city landfill open to the public (Payson City)"
}
# Landfills with surface work seen on photos or found in records, 2015 or later.
WORK = {
 "802": "bare 2014, solar panels by 2018",
 "1784": "new cover between 2019 and 2021",
 "1895": "closing work to 2016",
 "961": "solar panels between 2017 and 2019",
 "957": "solar by 2015, soil work to 2023",
 "958": "solar panels 2015 to 2017",
 "753": "new cap 2015 to 2017",
 "1737": "top reworked, new surface 2021",
 "1066": "large bare area 2020",
 "1841": "solar panels 2019 to 2021",
 "333": "large soil work 2018 to 2022",
 "160": "new cover 2020",
 "2143": "solar by 2014, more by 2018",
 "1846": "cap or grass 2016, solar by 2021",
 "1791": "bare and reworked, most in 2021",
 "778": "capping to about 2016",
 "121": "closing work to about 2016",
 "1567": "regraded about 2016 to 2018",
 "475": "soil and building work on the west side 2019 to 2023",
 "347": "storage lots spread 2016 to 2020",
 "320": "composting on top in every photo",
 "329": "composting to about 2018",
 "11981": "bare in 2015",
 "12102": "activity on top in every photo",
 "1928": "bare to about 2015",
 "1740": "small bare patches 2019",
 "1": "yard at the east end",
 "315": "small bare patch 2020",
 "124": "no work in the photos (last one 2022); new cover 2022 to 2024 in public records"
}
OPEN, WORK = [int(k) for k in OPEN], [int(k) for k in WORK]
