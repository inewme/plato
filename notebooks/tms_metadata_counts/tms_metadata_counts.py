# M1 遗留核实第 1 项（v9）：S3 full-metadata.csv（带标签、与官方对象一致）→ 逐组织终表
import subprocess, pandas as pd

subprocess.run(["wget", "-q", "-O", "/tmp/tms_meta.csv",
                "https://czb-tabula-muris-senis.s3.us-west-2.amazonaws.com/Metadata/"
                "tabula-muris-senis-full-metadata.csv"], check=True)
df = pd.read_csv("/tmp/tms_meta.csv", low_memory=False)
print("shape:", df.shape, "| cols:", list(df.columns), flush=True)
print("method levels:", df["method"].unique(), "| age levels:", sorted(df["age"].astype(str).unique()),
      "| mice per method:", df.groupby("method")["mouse.id"].nunique().to_dict(), flush=True)

# 一致性校验：与 v8 官方对象动物数对齐
chk = df.groupby(["method", "age", "sex"])["mouse.id"].nunique().reset_index(name="n_animals")
chk.to_csv("consistency_by_method_age_sex.csv", index=False)
print(chk.to_string(index=False), flush=True)

# 逐组织动物数（标签版）
g = (df.groupby(["method", "tissue", "age", "sex"])["mouse.id"]
       .nunique().reset_index(name="n_animals"))
g.to_csv("animals_by_method_tissue_age_sex.csv", index=False)
print("\n== all tissues (labeled) ==", flush=True)
print(g.to_string(index=False), flush=True)

# 肝：M2 门槛
liv = g[g["tissue"].str.contains("LIVER", case=False, na=False)]
liv.to_csv("liver_coverage_labeled.csv", index=False)
print("\n== liver ==", flush=True)
print(liv.to_string(index=False), flush=True)

# 肝 FACS QC-2
facs = df[(df["method"] == "facs") & (df["tissue"].str.contains("LIVER", case=False, na=False))]
cnt = facs.groupby(["age", "mouse.id", "cell_ontology_class"]).size().reset_index(name="n_cells")
cnt.to_csv("liver_facs_qc2_cellcounts.csv", index=False)
print("\n== liver FACS QC-2 ==", cnt["n_cells"].describe().round(1).to_string(),
      "| share<100:", round((cnt.n_cells < 100).mean(), 4), flush=True)

# droplet 每动物×组织细胞数
drop = df[df["method"] == "droplet"]
lib = drop.groupby(["tissue", "age", "mouse.id"]).size().reset_index(name="n_cells")
lib.to_csv("droplet_cells_per_animal_tissue.csv", index=False)
print("\n== droplet cells/animal x tissue ==", lib["n_cells"].describe().round(1).to_string(), flush=True)

# 肝的细胞规模（两方法）
livall = df[df["tissue"].str.contains("LIVER", case=False, na=False)]
print("\n== liver cells per method ==", livall.groupby("method").agg(
    n_cells=("cell", "count"), n_mice=("mouse.id", "nunique"),
    n_ages=("age", lambda s: sorted(set(s.astype(str))))).to_string(), flush=True)
print("DONE", flush=True)
