import pandas as pd

counts = pd.read_csv(
    "/Users/natashaprabhu/ACSEF_Endo2025/Data/Raw/GSE135485/GSE135485_Endometriosis_raw_counts.csv.gz",
    index_col=0
)
#general structure
print(counts.shape)
print(counts.head())
print(counts.tail())
print(counts.index[:10])
print(counts.columns[:10])

#remove genes with low counts
filtered = counts[counts.sum(axis=1) >= 10]
print(filtered.shape)

#remove duplicates
filtered = filtered[~filtered.index.duplicated(keep='first')]

#cleaned csv file
filtered.to_csv("GSE135485_cleaned_counts.csv")

