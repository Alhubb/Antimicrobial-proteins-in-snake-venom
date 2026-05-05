#load the relevant libraries
library(readxl)
library(ggplot2)
library(FSA)

#Read in the files
EcWVS_Tidy <- read_excel("EcWVS_Tidy.xlsx")
EcDP_Tidy <- read_excel("EcDP_Tidy.xlsx")
EcMoss_Tidy <- read_excel("EcMoss_Tidy.xlsx")
EcSub_Tidy <- read_excel("EcSub_Tidy.xlsx")
KpWVS_Tidy <- read_excel("KpWVS_Tidy.xlsx")
KpDP_Tidy <- read_excel("KpDP_Tidy.xlsx")

#We must convert Samples or Fraction to a factor in each as they are the 'levels' for the test
EcWVS_Tidy$Sample <- factor(EcWVS_Tidy$Sample)
EcDP_Tidy$Sample <- factor(EcDP_Tidy$Sample)
EcMoss_Tidy$Fraction <- factor(EcMoss_Tidy$Fraction)
EcSub_Tidy$Fraction <- factor(EcSub_Tidy$Fraction)
KpWVS_Tidy$Sample <- factor(KpWVS_Tidy$Sample)
KpDP_Tidy$Sample <- factor(KpDP_Tidy$Sample)

#Run a KW test for each set
EcWVS_KW <- kruskal.test(Value ~ Sample, data = EcWVS_Tidy)
print(EcWVS_KW$p.value)
EcDP_KW <- kruskal.test(Value ~ Sample, data = EcDP_Tidy)
print(EcDP_KW$p.value)
EcMoss_KW <- kruskal.test(Value ~ Fraction, data = EcMoss_Tidy)
print(EcMoss_KW$p.value)
EcSub_KW <- kruskal.test(Value ~ Fraction, data = EcSub_Tidy)
print(EcSub_KW$p.value)
KpWVS_KW <- kruskal.test(Value ~ Sample, data = KpWVS_Tidy)
print(KpWVS_KW$p.value)
KpDP_KW <- kruskal.test(Value ~ Sample, data = KpDP_Tidy)
print(EcDP_KW$p.value)

#All significant so move to post-hoc tests
#here we will use the Dunn test and extract just the vs PBS and vs Cipro
#We will use bh adjustment as we have few comparisons
#We then add the labels of those that are significant to the ggplot for each of the 2 comparisons
EcWVS_dunn <- dunnTest(Value ~ Sample, data = EcWVS_Tidy, method = "bh")

#Extract PBS only then add a * for the comparisons and extract the name of the matching partner
EcWVS_PBS_comparisons <- subset(EcWVS_dunn$res, grepl("PBS", Comparison))
EcWVS_PBS_sig <- subset(EcWVS_PBS_comparisons, P.adj < 0.05)
print(EcWVS_PBS_sig)
EcWVS_PBS_sig$label <- "*"
EcWVS_PBS_sig <- EcWVS_PBS_sig %>%
  mutate(NonPBS = ifelse(grepl(paste0("^", "PBS"), Comparison),
                             sub(paste0("PBS", " - "), "", Comparison),
                             sub(paste0(" - ", "PBS"), "", Comparison)))

#Repeat with cipro but for those non-significant and use a ^
EcWVS_Cipro_comparisons <- subset(EcWVS_dunn$res, grepl("Ciprofloxacin", Comparison))
EcWVS_Cipro_sig <- subset(EcWVS_Cipro_comparisons, P.adj > 0.05)
print(EcWVS_Cipro_sig)
EcWVS_Cipro_sig$label <- "^"
EcWVS_Cipro_sig <- EcWVS_Cipro_sig %>%
  mutate(NonCipro = ifelse(grepl(paste0("^", "Ciprofloxacin"), Comparison),
                         sub(paste0("Ciprofloxacin", " - "), "", Comparison),
                         sub(paste0(" - ", "Ciprofloxacin"), "", Comparison)))

ggplot(EcWVS_Tidy, aes(x=Sample, y=Value)) +
  geom_boxplot()+
  geom_dotplot(binaxis='y', stackdir='center', dotsize=0.4)+
  labs(x="Sample", y= "Absorbance at 600nm") +
  theme(axis.text.x =element_text(size=18, angle = 90, vjust = 0.5, hjust=1), axis.text.y = element_text(size = 18), axis.title=element_text(size=20,face="bold"), legend.position="none")+
  scale_x_discrete(limits=c('D. russelii', 'N. nigricollis [NGA]', 'C. rhodostoma', 'B. arietans', 'N. naja', 'D. polylepis', 'N. mossambica', 'N. nigricollis [TZA]', 'N. pallida', 'D. angusticeps', 'H. haemachatus', 'E. romani', 'N. subfulva', 'N. haje', 'PBS', 'Ciprofloxacin', 'CA-MHB', 'E. coli NCTC 86'))+
  ylim(0, 1)+
  geom_hline(yintercept=0.273, linetype = "dashed")+
  geom_text(data = EcWVS_PBS_sig,
            aes(x = NonPBS, y = 0.85, label = label), fontface="bold", size=12,
            inherit.aes = FALSE)+
  geom_text(data = EcWVS_Cipro_sig,
            aes(x = NonCipro, y = 0.95, label = label), fontface="bold", size=12,
            inherit.aes = FALSE)

#Repeat for the EcDP
EcDP_dunn <- dunnTest(Value ~ Sample, data = EcDP_Tidy, method = "bh")
EcDP_PBS_comparisons <- subset(EcDP_dunn$res, grepl("PBS", Comparison))
EcDP_PBS_sig <- subset(EcDP_PBS_comparisons, P.adj < 0.05)
print(EcDP_PBS_sig)
EcDP_PBS_sig$label <- "*"
EcDP_PBS_sig <- EcDP_PBS_sig %>%
  mutate(NonPBS = ifelse(grepl(paste0("^", "PBS"), Comparison),
                         sub(paste0("PBS", " - "), "", Comparison),
                         sub(paste0(" - ", "PBS"), "", Comparison)))
EcDP_Cipro_comparisons <- subset(EcDP_dunn$res, grepl("Ciprofloxacin", Comparison))
EcDP_Cipro_sig <- subset(EcDP_Cipro_comparisons, P.adj > 0.05)
print(EcDP_Cipro_sig)
EcDP_Cipro_sig$label <- "^"
EcDP_Cipro_sig <- EcDP_Cipro_sig %>%
  mutate(NonCipro = ifelse(grepl(paste0("^", "Ciprofloxacin"), Comparison),
                           sub(paste0("Ciprofloxacin", " - "), "", Comparison),
                           sub(paste0(" - ", "Ciprofloxacin"), "", Comparison)))

ggplot(EcDP_Tidy, aes(x=Sample, y=Value)) +
  geom_boxplot()+
  geom_dotplot(binaxis='y', stackdir='center', dotsize=0.4)+
  labs(x="Sample", y= "Absorbance at 600nm") +
  theme(axis.text.x =element_text(size=18, angle = 90, vjust = 0.5, hjust=1), axis.text.y = element_text(size = 18), axis.title=element_text(size=20,face="bold"), legend.position="none")+
  scale_x_discrete(limits=c('N. nigricollis [NGA]', 'N. mossambica', 'N. nigricollis [TZA]', 'N. pallida', 'H. haemachatus', 'N. subfulva', 'PBS', 'Ciprofloxacin', 'CA-MHB', 'E. coli NCTC 86'))+
  ylim(0, 1)+
  geom_hline(yintercept=0.296, linetype = "dashed")+
  geom_text(data =EcDP_PBS_sig,
            aes(x = NonPBS, y = 0.85, label = label), fontface="bold", size=12,
            inherit.aes = FALSE)+
  geom_text(data = EcDP_Cipro_sig,
            aes(x = NonCipro, y = 0.95, label = label), fontface="bold", size=12,
            inherit.aes = FALSE)


#Repeat but on the fractions but without Ciprofloxacin comparison
EcMoss_dunn <- dunnTest(Value ~ Fraction, data = EcMoss_Tidy, method = "bh")
EcMoss_PBS_comparisons <- subset(EcMoss_dunn$res, grepl("PBS", Comparison))
EcMoss_PBS_sig <- subset(EcMoss_PBS_comparisons, P.adj < 0.05)
print(EcMoss_PBS_sig)
EcMoss_PBS_sig$label <- "*"
EcMoss_PBS_sig <- EcMoss_PBS_sig %>%
  mutate(NonPBS = ifelse(grepl(paste0("^", "PBS"), Comparison),
                         sub(paste0("PBS", " - "), "", Comparison),
                         sub(paste0(" - ", "PBS"), "", Comparison)))

ggplot(EcMoss_Tidy, aes(x=Fraction, y=Value)) +
  geom_boxplot()+
  geom_dotplot(binaxis='y', stackdir='center', dotsize=0.4)+
  labs(x="Sample", y= "Absorbance at 600nm") +
  theme(axis.text.x =element_text(size=18, angle = 90, vjust = 0.5, hjust=1), axis.text.y = element_text(size = 18), axis.title=element_text(size=20,face="bold"), legend.position="none")+
  scale_x_discrete(limits=c('5', '6', '7', '8', '9', '10', '11', '12', '13', '14', '15', '16', '17', '18', '19', '20', '21', '22', '23', '24', '25', '26', '27', '28', '29', '30', '31', '32', '33', '34', '35', '36', '37', 'Unbound', 'PBS', 'Ciprofloxacin', 'CA-MHB', 'E. coli NCTC 86'))+
  ylim(0, 0.5)+
  geom_hline(yintercept=0.247, linetype = "dashed")+
  geom_text(data =EcMoss_PBS_sig,
            aes(x = NonPBS, y = 0.4, label = label), fontface="bold", size=12,
            inherit.aes = FALSE)

EcSub_dunn <- dunnTest(Value ~ Fraction, data = EcSub_Tidy, method = "bh")
EcSub_PBS_comparisons <- subset(EcSub_dunn$res, grepl("PBS", Comparison))
EcSub_PBS_sig <- subset(EcSub_PBS_comparisons, P.adj < 0.05)
print(EcSub_PBS_sig)
EcSub_PBS_sig$label <- "*"
EcSub_PBS_sig <- EcSub_PBS_sig %>%
  mutate(NonPBS = ifelse(grepl(paste0("^", "PBS"), Comparison),
                         sub(paste0("PBS", " - "), "", Comparison),
                         sub(paste0(" - ", "PBS"), "", Comparison)))

ggplot(EcSub_Tidy, aes(x=Fraction, y=Value)) +
  geom_boxplot()+
  geom_dotplot(binaxis='y', stackdir='center', dotsize=0.4)+
  labs(x="Sample", y= "Absorbance at 600nm") +
  theme(axis.text.x =element_text(size=18, angle = 90, vjust = 0.5, hjust=1), axis.text.y = element_text(size = 18), axis.title=element_text(size=20,face="bold"), legend.position="none")+
  scale_x_discrete(limits=c('5', '6', '7', '8', '9', '10', '11', '12', '13', '14', '15', '16', '17', '18', '19', '20', '21', '22', '23', '24', '25', '26', '27', '28', '29', '30', '31', '32', '33', '34', '35', '36', '37', '38', 'Unbound', 'PBS', 'Ciprofloxacin', 'CA-MHB', 'E. coli NCTC 86'))+
  ylim(0, 0.5)+
  geom_hline(yintercept=0.254, linetype = "dashed")+
  geom_text(data =EcSub_PBS_sig,
            aes(x = NonPBS, y = 0.4, label = label), fontface="bold", size=12,
            inherit.aes = FALSE)
			
#Repeat but on whole venom vs Klebsiella
KpWVS_dunn <- dunnTest(Value ~ Sample, data = KpWVS_Tidy, method = "bh")
KpWVS_PBS_comparisons <- subset(KpWVS_dunn$res, grepl("PBS", Comparison))
KpWVS_PBS_sig <- subset(KpWVS_PBS_comparisons, P.adj < 0.05)
print(KpWVS_PBS_sig)
KpWVS_PBS_sig$label <- "*"
KpWVS_PBS_sig <- KpWVS_PBS_sig %>%
  mutate(NonPBS = ifelse(grepl(paste0("^", "PBS"), Comparison),
                             sub(paste0("PBS", " - "), "", Comparison),
                             sub(paste0(" - ", "PBS"), "", Comparison)))
							 
KpWVS_Cipro_comparisons <- subset(KpWVS_dunn$res, grepl("Ciprofloxacin", Comparison))
KpWVS_Cipro_sig <- subset(KpWVS_Cipro_comparisons, P.adj > 0.05)
print(KpWVS_Cipro_sig)
KpWVS_Cipro_sig$label <- "^"
KpWVS_Cipro_sig <- KpWVS_Cipro_sig %>%
  mutate(NonCipro = ifelse(grepl(paste0("^", "Ciprofloxacin"), Comparison),
                         sub(paste0("Ciprofloxacin", " - "), "", Comparison),
                         sub(paste0(" - ", "Ciprofloxacin"), "", Comparison)))
						 
ggplot(KpWVS_Tidy, aes(x=Sample, y=Value)) +
  geom_boxplot()+
  geom_dotplot(binaxis='y', stackdir='center', dotsize=0.4)+
  labs(x="Sample", y= "Absorbance at 600nm") +
  theme(axis.text.x =element_text(size=18, angle = 90, vjust = 0.5, hjust=1), axis.text.y = element_text(size = 18), axis.title=element_text(size=20,face="bold"), legend.position="none")+
  scale_x_discrete(limits=c('D. russelii', 'N. nigricollis [NGA]', 'C. rhodostoma', 'B. arietans', 'N. naja', 'D. polylepis', 'N. mossambica', 'N. nigricollis [TZA]', 'N. pallida', 'D. angusticeps', 'H. haemachatus', 'E. romani', 'N. subfulva', 'N. haje', 'PBS', 'Ciprofloxacin', 'CA-MHB', 'K. pneumoniae NCTC 13696'))+
  ylim(0, 1)+
  geom_hline(yintercept=0.605, linetype = "dashed")+
  geom_text(data = KpWVS_PBS_sig,
            aes(x = NonPBS, y = 0.85, label = label), fontface="bold", size=12,
            inherit.aes = FALSE)+
  geom_text(data = KpWVS_Cipro_sig,
            aes(x = NonCipro, y = 0.95, label = label), fontface="bold", size=12,
            inherit.aes = FALSE)
			
#Repeat but on dialysed venom vs Klebsiella
KpDP_dunn <- dunnTest(Value ~ Sample, data = KpDP_Tidy, method = "bh")
KpDP_PBS_comparisons <- subset(KpDP_dunn$res, grepl("PBS", Comparison))
KpDP_PBS_sig <- subset(KpDP_PBS_comparisons, P.adj < 0.05)
print(KpDP_PBS_sig)
KpDP_PBS_sig$label <- "*"
KpDP_PBS_sig <- KpDP_PBS_sig %>%
  mutate(NonPBS = ifelse(grepl(paste0("^", "PBS"), Comparison),
                             sub(paste0("PBS", " - "), "", Comparison),
                             sub(paste0(" - ", "PBS"), "", Comparison)))
							 
KpDP_Cipro_comparisons <- subset(KpDP_dunn$res, grepl("Ciprofloxacin", Comparison))
KpDP_Cipro_sig <- subset(KpDP_Cipro_comparisons, P.adj > 0.05)
print(KpDP_Cipro_sig)
KpDP_Cipro_sig$label <- "^"
KpDP_Cipro_sig <- KpDP_Cipro_sig %>%
  mutate(NonCipro = ifelse(grepl(paste0("^", "Ciprofloxacin"), Comparison),
                         sub(paste0("Ciprofloxacin", " - "), "", Comparison),
                         sub(paste0(" - ", "Ciprofloxacin"), "", Comparison)))
						 
ggplot(KpDP_Tidy, aes(x=Sample, y=Value)) +
  geom_boxplot()+
  geom_dotplot(binaxis='y', stackdir='center', dotsize=0.4)+
  labs(x="Sample", y= "Absorbance at 600nm") +
  theme(axis.text.x =element_text(size=18, angle = 90, vjust = 0.5, hjust=1), axis.text.y = element_text(size = 18), axis.title=element_text(size=20,face="bold"), legend.position="none")+
  scale_x_discrete(limits=c('N. nigricollis [NGA]', 'N. mossambica', 'N. nigricollis [TZA]', 'N. pallida', 'H. haemachatus', 'N. subfulva', 'PBS', 'Ciprofloxacin', 'CA-MHB', 'K. pneumoniae NCTC 13696'))+
  ylim(0, 1)+
  geom_hline(yintercept=0.41, linetype = "dashed")+
  geom_text(data = KpDP_PBS_sig,
            aes(x = NonPBS, y = 0.85, label = label), fontface="bold", size=12,
            inherit.aes = FALSE)+
  geom_text(data = KpDP_Cipro_sig,
            aes(x = NonCipro, y = 0.95, label = label), fontface="bold", size=12,
            inherit.aes = FALSE)