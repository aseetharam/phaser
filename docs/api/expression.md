# Expression Module

Expression analysis for homeolog pairs.

## Homeolog Expression

Extract and analyze expression for homeolog pairs.

- `extract_homeolog_expression()` - Extract expression for homeolog pairs
- `HomeologExpression` - Container for homeolog expression data

## Expression Bias

Calculate expression bias between homeologs.

- `calculate_expression_bias()` - Calculate bias statistics
- `BiasResult` - Container for bias analysis results
- `BiasCategory` - Enum of bias categories (SG1_DOMINANT, SG2_DOMINANT, BALANCED)

## Dominance Analysis

Test for genome-wide subgenome dominance.

- `test_subgenome_dominance()` - Statistical test for dominance
- `DominanceResult` - Results of dominance testing

## Condition-specific Bias

Compare expression bias across conditions.

- `ConditionBiasAnalyzer` - Compare bias between conditions
- Identify genes with differential bias
