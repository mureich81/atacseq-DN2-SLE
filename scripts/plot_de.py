import pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

df = pd.read_csv("DE_core6_sig_clean.csv")            # 726 значимых пиков (padj < 0.05)
df["direction"] = ["Lupus" if x > 0 else "Healthy" for x in df["log2FoldChange"]]
df["region"] = df["Annotation"].fillna("NA").str.split("(").str[0].str.strip()

fig, ax = plt.subplots(1, 2, figsize=(12, 5))

# A: число пиков по типу района и направлению изменения
tab = pd.crosstab(df["region"], df["direction"]).loc[["promoter-TSS", "exon", "intron", "TTS", "Intergenic"]]
tab[["Healthy", "Lupus"]].plot.barh(ax=ax[0], color=["#3b6fd8", "#e8457a"])
ax[0].set_xlabel("число значимых пиков")
ax[0].set_ylabel("")
ax[0].set_title("A. Где лежат значимые пики\n(в какой группе доступность выше)")

# B: 20 самых значимых пиков
top = df.sort_values("padj").head(20).iloc[::-1]
labels = top["Gene Name"].fillna("") + " (" + top["region"] + ")"
ax[1].barh(labels, top["log2FoldChange"],
           color=["#e8457a" if x > 0 else "#3b6fd8" for x in top["log2FoldChange"]])
ax[1].axvline(0, color="black", lw=0.8)
ax[1].set_xlabel("log2 fold change (Lupus / Healthy)")
ax[1].set_title("B. 20 самых значимых пиков\n(ближайший ген, тип района)")

plt.tight_layout()
plt.savefig("DE_core6_summary.png", dpi=150)
print(tab)
