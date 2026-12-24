# Genotyping ML Pipeline (XChiMar)

The **XChiMar pipeline** consists of five steps to extract features from VCF files, train the XGBoost model, and apply genotype correction to gVCF-derived genotypes.

This pipeline supports reproducible machine learning-based genotyping correction in chimeric marmosets.

Shell scripts are in `Pipeline/Shell/` and R scripts are in `Pipeline/R/`. Set the input and output paths in each script to suit your environment. Each script can be executed independently to follow the full workflow.

File paths in the analysis scripts are placeholders (`/path/to/...`); the processed training and test data are not publicly distributed. Raw sequencing data are available at NCBI SRA (PRJNA1083569).

---

## ⚙️ Step-by-Step Workflow

### ✅ Step 1: Parse Genotype Features from gVCF
📄 **Script**: [`process_total_Vcf_parsing_Step1.sh`](./Pipeline/Shell/process_total_Vcf_parsing_Step1.sh)

Extracts variant features from a standard VCF file generated using `GATK` or parsed with `bcftools query`.

**Output**: `{sample}_vcf_parsing_output/{sample}_output.txt` file per sample, containing the following tab-delimited columns:
```
CHROM	POS	REF	ALT	QUAL	GT	DP	AD
```
where:
- `GT`: genotype
- `DP`: total depth
- `AD`: allele depth

These parsed files serve as machine learning test inputs for downstream genotype correction.

🛠️ **Command:**
```bash
bash process_total_Vcf_parsing_Step1.sh
```

---

### ✅ Step 2: Prepare Output Directory Structure *(Optional)*
📄 **Script**: [`Final_directory_create_code_Step2.sh`](./Pipeline/Shell/Final_directory_create_code_Step2.sh)

Creates a `final/` directory in each `{sample}_vcf_parsing_output/` directory to store:
- Predicted genotypes and performance metrics (Step 4)
- Corrected VCFs (Step 5)

🛠️ **Command:**
```bash
bash Final_directory_create_code_Step2.sh
```

---

### ✅ Step 3: Train XGBoost Model with Nested CV
📄 **Script**: [`Xgboost_AB_alt_nested_cv_code_Step3.txt`](./Pipeline/R/Xgboost_AB_alt_nested_cv_code_Step3.txt)

- Uses training data from I4938 (hair follicle sample) with AB_alt as the feature
- Performs 5-fold nested cross-validation
- Evaluates on both internal and independent test data (e.g., 1722300M)

🛠️ **Command:**
```bash
Rscript Xgboost_AB_alt_nested_cv_code_Step3.txt
```

---

### ✅ Step 4: Predict Genotypes with Trained Model
📄 **Script**: [`VCF_genotyping_Pipeline_code_Step4.txt`](./Pipeline/R/VCF_genotyping_Pipeline_code_Step4.txt)

- Calculates allele balance (AB) ratios: `ALT / (REF + ALT)`
- Applies the trained model from Step 3
- Outputs results in `final/`:
  - `annotation.txt`: Predicted genotypes
  - `metrics.txt`: Performance metrics (precision, recall, F1-score, etc.)

🛠️ **Command:**
```bash
Rscript VCF_genotyping_Pipeline_code_Step4.txt
```

---

### ✅ Step 5: Annotate and Finalize Corrected VCF
📄 **Script**: [`I4938_Annotate_predicted_genotypes_in_total_VCF_Step5.sh`](./Pipeline/Shell/I4938_Annotate_predicted_genotypes_in_total_VCF_Step5.sh)

- Updates `GT` field in original gVCF using `annotation.txt`
- Cleans GT formatting by removing colons
- Compresses and indexes final `.vcf.gz` file using `bgzip` and `tabix`

🛠️ **Command:**
```bash
bash I4938_Annotate_predicted_genotypes_in_total_VCF_Step5.sh
```

---

## 📁 File Structure

```plaintext
genotyping_ml_pipeline/
├── Pipeline/
│   ├── Shell/
│   │   ├── process_total_Vcf_parsing_Step1.sh
│   │   ├── Final_directory_create_code_Step2.sh
│   │   └── I4938_Annotate_predicted_genotypes_in_total_VCF_Step5.sh
│   └── R/
│       ├── Xgboost_AB_alt_nested_cv_code_Step3.txt
│       └── VCF_genotyping_Pipeline_code_Step4.txt
├── Models/
│   ├── Logistic_regression/
│   ├── Randomforest/
│   ├── xgboost/
│   ├── Light_GBM/
│   ├── MLP/
│   └── final_model/
├── XChimar_source_code/
│   └── code/
│       ├── run_XChiMar.sh
│       ├── config.yaml
│       └── xgboost_final_model.rds
└── README.md
```

---

## 🔒 License

This project is licensed under the [MIT License](../LICENSE) with a patent notice. See the LICENSE file for details.
For commercial use or questions regarding the pending patent, please contact [grf@pgi.re.kr](mailto:grf@pgi.re.kr).


