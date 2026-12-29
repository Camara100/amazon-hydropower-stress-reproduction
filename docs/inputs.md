# Input contract

Use UTF-8 comma-separated files, decimal points and YYYY-MM months. Preserve archived order. The independent contract is a JSON object with one exact basename per key and the lowercase SHA-256 of the corresponding file as value. Do not put it in the input directory. The directory accepts no additional entries or symbolic links. Obtain the expected contract digest separately. The companion summary file sits outside the directory. Its seven rows contain SA and BM values, without a header, in this order: mean, sample standard deviation, minimum, first quartile, median, third quartile, maximum. Use Celsius.

src/meta/schema.json specifies data row count, width, header or empty list, and zero-based numeric fields. The first six files have headers. All other inputs are headerless.

| File | Fields in order and role |
|---|---|
| P02.csv | Plant, month, series, value. Prepared log generation, natural flow, adjusted temperature, rainfall and step indicators. Preserve each series in chronological order. |
| P03.csv | Plant, month, variable, physical value. Natural flow and selected gauges only. |
| P04.csv | Model, one-based position, term, fixed coefficient. |
| P06.csv | Model, window, starting month, local and joint season labels. |
| auditplan.csv | Same plan as models.csv without role. Three diagnostic contrasts only. |
| auditcoef.csv | Same fields as P04 for the three diagnostic contrasts. |
| windows | Model, window, start. Filename has no extension. |
| cov.csv | Model, covariance method, row term, column term, covariance. Full HC1 and HAC4 squares in coefficient order. |
| quantiles.csv | Model, covariance, case, duration, horizon, measure, valid, invalid, stable, then three quantiles for valid and three for stable draws, in ascending probability order (0.025, 0.5, 0.975). |
| coef.csv | Model, temperature treatment, term, coefficient. |
| temp.csv | Plant, month, TC, TA, STLC. Restricted transformed treatments only. Exclude original temperature levels. |
| x13.csv | Plant, start, case, duration, calendar month, physical change, adjusted change, applied change. |
| beta.csv | Quarterly specification, term, coefficient. |
| index.csv | Year, month, IPCA index number. |
| months.csv | Plant, year, month, quarter, monthly mean MW. |
| nom.csv | Vintage, plant, year, quarter, revenue, signed cost, optional adjustment. Retain the source accounting scale. |
| spec.csv | ID, variant, plant, outcome, route, model, support, sample size. |

The schema is a structural check. It cannot establish permissions, correct units or authenticity without trusted source records. The 17-file contract depends on a specific prepared vintage. Obtaining data from a provider alone will not recreate it.
