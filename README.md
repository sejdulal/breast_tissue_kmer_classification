# breast_tissue_kmer_classification
Classifying breast tissue as cancerous or non-cancerous using k-mer frequency features from RNA-seq reads. 
My role: Built the logistic regression models and the patient-grouped cross-validation. 

Data: 
Source: NCBI Bioproject (https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1542155)
Samples: 24 RNA-seq samples
        Cancerous: advanced breast cancer (ABC) and early breast cancer (EBC) 
        Non-cancerous: matched adjacent non-tumor tissue (ABCA) and benign breast tumor (BBT) 
Raw sequencing files are not included because of their size. 

Methods: 
k-merization: counted k-mer frequencies for k=2, 3, and 4 (performed by teammate) 
Normalization: converted counts to relative frequencies (performed by teammate) 
Model: logistic regression for each k (my role); LDA/ QDA (performed by teammate) 
Validation: patient-grouped cross-validation (groupKFold) and LOOCV
Metrics: accuracy, sensitivity, specificity

Team: Aaishah, Sejal, Zainab, Univeristy of Texas at Arlington, ASDS 5303, Fall 2026
