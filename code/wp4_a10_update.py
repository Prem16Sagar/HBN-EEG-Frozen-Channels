# WP4 step 4 of 4 (third review, item 36): record A10's classification after its full text was
# retrieved and verified by the first author (Yasin et al. 2025, Bioengineering 12, 1032; section 3,
# p. 8), and drop A12, which could be neither retrieved nor attributed (it stays in the screening log).
# Run order: wp4_make_audit_tables.py -> wp4_a3_update.py -> wp4_spotcheck_update.py -> wp4_a10_update.py
import pandas as pd
t = pd.read_csv("audit_table.csv")
row = dict(record="PMC12562131; Bioengineering 12, 1032 (doi:10.3390/bioengineering12101032)",
           authors_year="Yasin et al., 2025",
           data_distribution="original HBN release via FCP-INDI (accessed 20 Aug 2025); resting EEG, n = 100",
           channel_detection="yes", detector_type="bad-channel detection/interpolation, method not stated",
           reference="average (re-referenced offline from Cz)", order_category="Not reported",
           location_in_paper="Section 3 (Dataset), p. 8; Data Availability",
           notes="full text retrieved after the others; classification verified by the first author")
for k, v in row.items():
    t.loc[t.audit_id == "A10", k] = v
t = t[t.audit_id != "A12"]
t.to_csv("audit_table.csv", index=False)
print(t.order_category.value_counts())
