# create_db.py — база endometriosis_db в Spark SQL
# Запуск: docker exec spark-master spark-submit \
#           --master spark://spark-master:7077 /opt/scripts/create_db.py

from pyspark.sql import SparkSession
from pyspark.sql import functions as F

HDFS = "hdfs://namenode:9000"

spark = (
    SparkSession.builder.appName("endometriosis-db-init")
    .config("spark.sql.shuffle.partitions", "8")
    .config("spark.sql.warehouse.dir", f"{HDFS}/user/hive/warehouse")
    .config("spark.sql.warehouse.dir", f"{HDFS}/user/hive/warehouse")  # таблицы в HDFS
    .config(
        "javax.jdo.option.ConnectionURL",
        "jdbc:derby:;databaseName=/opt/spark/derby/metastore_db;create=true",
    )
    .config("spark.hadoop.hive.metastore.warehouse.dir", f"{HDFS}/user/hive/warehouse")
    .enableHiveSupport()
    .getOrCreate()
)
spark.sparkContext.setLogLevel("WARN")

# ---------- 1. Когорта из HDFS ----------
df = spark.read.csv(
    f"{HDFS}/endometriosis/raw/endometriosis_genotypes.csv",
    header=True,
    inferSchema=True,
    nullValue="NA",
)

clean = df.where(
    F.col("stage").isin("I", "II", "III", "IV") & F.col("dosage").isNotNull()
)

patients = clean.select("patient_id", "age", "bmi", "stage", "pain_vas").distinct()

markers = clean.select(
    "patient_id",
    "rsid",
    "gene",
    "chr",
    "pos",
    "effect_allele",
    "eaf",
    "or_per_copy",
    "dosage",
)

# ген может быть склеен запятой ('CDC42,WNT4') -> разворачиваем в строки
markers_long = (
    markers.withColumn("gene_single", F.explode(F.split(F.col("gene"), ",")))
    .withColumn("gene_single", F.trim(F.col("gene_single")))
    .drop("gene")
    .withColumnRenamed("gene_single", "gene")
)

# ---------- 2. gene_annotations из variants_reference.csv ----------
ref = spark.read.csv(
    f"{HDFS}/endometriosis/ref/variants_reference.csv",
    header=True,
    inferSchema=True,
)

annotations_base = (
    ref.withColumn("gene_single", F.explode(F.split(F.col("gene"), ",")))
    .withColumn("gene_single", F.trim(F.col("gene_single")))
    .groupBy(
        F.col("gene_single").alias("gene"),
        F.col("chr").cast("string").alias("chromosome"),
    )
    .agg(
        F.first("pos").alias("pos_hg38"),
        F.max("or_per_copy").alias("or_max"),
        F.max("eaf").alias("eaf"),
    )
)

BANDS = {
    "WNT4": "1p36.12",
    "CDC42": "1p36.12",
    "MIR4418": "1p36.12",
    "GREB1": "2p25.1",
    "KDR": "4q12",
    "RN7SL822P": "4q12",
    "SYNE1": "6q25.1",
    "ESR1": "6q25.1",
    "LINC03007": "7p15.2",
    "MIR148A": "7p15.2",
    "CDKN2B-AS1": "9p21.3",
    "VEZT": "12q22",
}
ROLES = {
    "WNT4": "сигнальный путь Wnt, развитие мюллеровых протоков",
    "GREB1": "регуляция рецепторов эстрогена, пролиферация эндометрия",
    "ESR1": "рецептор эстрогена альфа, гормональная регуляция",
    "VEZT": "клеточная адгезия, транспорт везикул",
    "KDR": "рецептор VEGF, ангиогенез",
    "CDKN2B-AS1": "лнкРНК, регуляция клеточного цикла (9p21.3)",
    "SYNE1": "структура ядра; локус 6q25.1, регуляторно связан с ESR1",
    "CDC42": "цитоскелет и клеточный цикл",
    "LINC03007": "лнкРНК, локус 7p15.2",
    "MIR148A": "микроРНК, локус 7p15.2",
    "MIR4418": "микроРНК, локус 1p36.12",
    "RN7SL822P": "псевдоген РНК, локус 4q12",
}

band_df = spark.createDataFrame(list(BANDS.items()), ["gene", "band"])
role_df = spark.createDataFrame(list(ROLES.items()), ["gene", "role"])

annotations = annotations_base.join(band_df, on="gene", how="left").join(
    role_df, on="gene", how="left"
)

# если ESR1/VEZT в справочнике всё же отсутствуют — добавляем строки-заглушки,
# чтобы справочник покрывал все гены из задания

present = {r["gene"] for r in annotations.select("gene").distinct().collect()}
missing = [g for g in ("VEZT",) if g not in present]
if missing:
    rows = [(g, "12", None, None, None, BANDS.get(g), ROLES.get(g)) for g in missing]
    miss_df = spark.createDataFrame(rows, schema=annotations.schema)
    annotations = annotations.unionByName(miss_df)


# ---------- 3. biomarker_norms ----------
norms_data = [
    # code,   unit,    m_norm, sd_norm, m_path,  sd_path, z_thr, cutoff
    ("ca125", "ед/мл", 16.65, 1.79, 62.65, 10.69, 2.0, 35.0),
    ("il6", "пг/мл", 13.98, 3.17, 30.42, 6.43, 2.0, 30.0),
    ("il32", "нг/мл", 631.10, 120.23, 1111.24, 149.59, 2.0, 1111.24),
    ("bdnf", "пг/мл", 25.66, 3.30, 30.42, 7.41, 2.0, 32.26),
    ("vegf", "пг/мл", 170.00, 25.50, 266.50, 72.91, 2.0, 266.50),
]
norms = spark.createDataFrame(
    norms_data,
    ["code", "unit", "m_norm", "sd_norm", "m_path", "sd_path", "z_threshold", "cutoff"],
)

# ---------- 4. Сохранение таблиц ----------
spark.sql("CREATE DATABASE IF NOT EXISTS endometriosis_db")

for name, d in [
    ("patients", patients),
    ("genetic_markers", markers_long),
    ("gene_annotations", annotations),
    ("biomarker_norms", norms),
]:
    d.write.mode("overwrite").saveAsTable(f"endometriosis_db.{name}")
    print(f"таблица {name}: {d.count()} строк")

spark.sql("DROP TABLE IF EXISTS endometriosis_db.genetic_markers_p")
(
    markers_long.write.partitionBy("gene")
    .mode("overwrite")
    .saveAsTable("endometriosis_db.genetic_markers_p")
)

# ---------- 5. (опционально) витрина результатов MapReduce ----------
try:
    mr = spark.read.csv(
        f"{HDFS}/endometriosis/out/snp_stage_freq/part-*",
        header=True,
        inferSchema=True,
        sep="\t",
    )
    mr.write.mode("overwrite").saveAsTable("endometriosis_db.allele_freq_stats")
    print(f"таблица allele_freq_stats: {mr.count()} строк")
except Exception as e:
    print("MapReduce-вывод не найден, таблица allele_freq_stats пропущена:", e)

# ---------- 6. Контроль ----------
print("Таблицы:")
spark.sql("SHOW TABLES IN endometriosis_db").show(truncate=False)

for g in ("WNT4", "SYNE1", "GREB1", "KDR"):
    n = spark.sql(f"""
        SELECT COUNT(DISTINCT patient_id) AS n
        FROM endometriosis_db.genetic_markers_p
        WHERE gene = '{g}' AND dosage > 0
    """).first()["n"]
    print(f"носителей {g}: {n}")

both = spark.sql("""
    SELECT COUNT(DISTINCT p.patient_id) AS n
    FROM endometriosis_db.patients p
    JOIN endometriosis_db.genetic_markers_p w
      ON p.patient_id = w.patient_id AND w.gene = 'WNT4' AND w.dosage > 0
    JOIN endometriosis_db.genetic_markers_p e
      ON p.patient_id = e.patient_id
      AND (e.gene = 'SYNE1' OR e.rsid = 'rs71575922')
      AND e.dosage > 0
    WHERE p.stage IN ('III', 'IV')
""").first()["n"]
print(f"III–IV стадия + WNT4 + SYNE1-локус: {both} пациенток")
