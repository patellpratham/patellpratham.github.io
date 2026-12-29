study <- read.csv(file.choose(), check.names = FALSE)
names(study) <- c("id", "session", "condition",
                  "word_list", "recall")
str(study)
head(study)
nrow(study)
sum(is.na(study))
table(study$id, study$condition)
table(study$word_list, study$condition)
summary(study$recall)
tapply(study$recall, study$condition, mean)
tapply(study$recall, study$condition, sd)
participant_means <- with(study,
                          tapply(recall, list(id, condition), mean))
participant_means
differences <- participant_means[, "Caffeinated"] -
  participant_means[, "Decaffeinated"]
differences
mean(differences)
sd(differences)
summary(differences)
n <- length(differences)
mean_difference <- mean(differences)
sd_difference <- sd(differences)
se_difference <- sd_difference / sqrt(n)
t_statistic <- mean_difference / se_difference
df <- n - 1
p_value <- 2 * (1 - pt(abs(t_statistic), df))
n
se_difference
t_statistic
df
p_value
t_critical <- qt(0.975, df)
ci_lower <- mean_difference -
  t_critical * se_difference
ci_upper <- mean_difference +
  t_critical * se_difference
c(ci_lower, ci_upper)
qqnorm(differences,
       main = "Normal Q-Q plot of paired differences")
qqline(differences)
matplot(1:2,
        t(participant_means[, c("Decaffeinated",
                                "Caffeinated")]),
        type = "b",
        col = 1:4,
        lty = 1,
        pch = 16,
        xaxt = "n",
        xlab = "Coffee condition",
        ylab = "Mean words recalled (out of 15)",
        ylim = c(8, 12),
        main = "Memory recall by participant")
axis(1, at = 1:2,
     labels = c("Decaf", "Caffeinated"))
legend("bottomright",
       legend = rownames(participant_means),
       col = 1:4,
       lty = 1,
       pch = 16,
       bty = "n")
boxplot(recall ~ condition,
        data = study,
        xlab = "Coffee condition",
        ylab = "Words recalled (out of 15)",
        main = "Recall scores by coffee condition")
tapply(study$recall, study$word_list, mean)
tapply(study$recall, study$session, mean)
power.t.test(n = 4,
             delta = 1.5,
             sd = 1.5,
             sig.level = 0.05,
             type = "paired",
             alternative = "two.sided")
power.t.test(power = 0.80,
             delta = 1.5,
             sd = 1.5,
             sig.level = 0.05,
             type = "paired",
             alternative = "two.sided")