#!/usr/bin/env python3
# queries.py — демонстрация SQL-запросов и DataFrame API (пункт 5 задания)
# Запуск: docker exec spark-master /opt/spark/bin/spark-submit \
#           --master spark://spark-master:7077 /opt/scripts/spark/queries.py

from pyspark.sql import SparkSession
from pyspark.sql import functions as F

HDFS = "hdfs://namenode:9000"

spark = (
    SparkSession.builder.appName("endometriosis-queries")
    .config("spark.sql.shuffle.partitions", "8")
    .config("spark.sql.warehouse.dir", f"{HDFS}/user/hive/warehouse")
    .config(
        "javax.jdo.option.ConnectionURL",
        "jdbc:derby:;databaseName=/opt/spark/derby/metastore_db;create=true",
    )
    .config("spark.hadoop.hive.metastore.warehouse.dir", f"{HDFS}/user/hive/warehouse")
    .enableHiveSupport()
    .getOrCreate()
)
spark.sparkContext.setLogLevel("WARN")
D = "endometriosis_db."

# ESR1-локус: сигнал 6q25.1 в GWAS Catalog аннотирован ближайшим геном SYNE1,
# rs71575922 используется как маркер регуляторной области ESR1
ESR1_LOCUS = (F.col("gene") == "SYNE1") & (F.col("rsid") == "rs71575922")

# ---------- Запрос 1: JOIN трёх таблиц ----------
# пациентки III-IV стадии с мутациями в WNT4 и ESR1-локусе
result = spark.sql("""
    SELECT p.patient_id, p.stage, p.pain_vas,
           g1.rsid AS wnt4_snp, g1.dosage AS wnt4_dosage,
           g2.rsid AS esr1_locus_snp, g2.dosage AS esr1_locus_dosage
    FROM endometriosis_db.patients p
    JOIN endometriosis_db.genetic_markers_p g1
         ON p.patient_id = g1.patient_id
        AND g1.gene = 'WNT4' AND g1.dosage > 0
    JOIN endometriosis_db.genetic_markers_p g2
         ON p.patient_id = g2.patient_id
        AND g2.gene = 'SYNE1' AND g2.rsid = 'rs71575922' AND g2.dosage > 0
    WHERE p.stage IN ('III', 'IV')
""")

n_rows = result.count()
n_patients = result.select("patient_id").distinct().count()
print(f"строк (пациентка x WNT4-SNP): {n_rows}")
print(f"уникальных пациенток III-IV стадия + WNT4 + ESR1-локус: {n_patients}")
result.show(10, truncate=False)

# --- DataFrame API — тот же результат, проверка эквивалентности ---
wnt4 = (
    spark.table(D + "genetic_markers_p")
    .where((F.col("gene") == "WNT4") & (F.col("dosage") > 0))
    .select(
        "patient_id",
        F.col("rsid").alias("wnt4_snp"),
        F.col("dosage").alias("wnt4_dosage"),
    )
)

esr1 = (
    spark.table(D + "genetic_markers_p")
    .where(ESR1_LOCUS & (F.col("dosage") > 0))
    .select(
        "patient_id",
        F.col("rsid").alias("esr1_locus_snp"),
        F.col("dosage").alias("esr1_locus_dosage"),
    )
)

api = (
    spark.table(D + "patients")
    .where(F.col("stage").isin("III", "IV"))
    .select("patient_id", "stage", "pain_vas")
    .join(wnt4, "patient_id")
    .join(esr1, "patient_id")
    .select(
        "patient_id",
        "stage",
        "pain_vas",
        "wnt4_snp",
        "wnt4_dosage",
        "esr1_locus_snp",
        "esr1_locus_dosage",
    )
)

assert api.exceptAll(result).count() == 0, "SQL и DataFrame-версии расходятся!"
assert result.exceptAll(api).count() == 0
print("SQL == DataFrame API: OK")

# ---------- Запрос 2: частота аллеля по стадиям (через JOIN с patients) ----------
# stage отсутствует в genetic_markers_p -> берём из patients
freq = spark.sql("""
    SELECT m.rsid, p.stage,
           SUM(m.dosage) / (2 * COUNT(*)) AS allele_freq,
           AVG(CASE WHEN m.dosage >= 1 THEN 1.0 ELSE 0.0 END) AS carrier_frac
    FROM endometriosis_db.genetic_markers_p m
    JOIN endometriosis_db.patients p ON p.patient_id = m.patient_id
    GROUP BY m.rsid, p.stage
""")
freq.orderBy("rsid", "stage").show(50)

# --- машинная сверка с результатом MapReduce (пункт 4) ---
try:
    mr = spark.table(D + "allele_freq_stats").withColumnRenamed(
        "allele_freq", "mr_freq"
    )
    delta = mr.join(
        freq.withColumnRenamed("allele_freq", "spark_freq"), ["rsid", "stage"]
    ).withColumn("delta", F.abs(F.col("mr_freq") - F.col("spark_freq")))
    mx = delta.agg(F.max("delta")).first()[0]
    print(f"Верификация MapReduce vs Spark SQL: макс. расхождение = {mx:.6f}")
except Exception as e:
    print("allele_freq_stats недоступна, сверка пропущена:", e)

# ---------- Запрос 3: справочник норм биомаркеров ----------
spark.table(D + "biomarker_norms").show(truncate=False)
spark.sql("""
    SELECT code, unit, m_norm, sd_norm,
           ROUND(m_norm + 2 * sd_norm, 2) AS z_alert_level, cutoff
    FROM endometriosis_db.biomarker_norms
    WHERE m_norm + 2 * sd_norm < cutoff
""").show()

# ---------- Запрос 4: JOIN с gene_annotations (третья таблица) ----------
spark.sql("""
    SELECT DISTINCT g.gene, a.band, a.role, COUNT(*) AS n_carriers
    FROM endometriosis_db.genetic_markers_p g
    JOIN endometriosis_db.gene_annotations a ON a.gene = g.gene
    WHERE g.dosage > 0
    GROUP BY g.gene, a.band, a.role
    ORDER BY n_carriers DESC
""").show(truncate=False)

spark.stop()
