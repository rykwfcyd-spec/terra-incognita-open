# Predicting the rotation of a tidal alias

In Boston, changing the start of a twelve-hour grid by six hours nearly reverses the fitted slow oscillation. The two intermediate starts distinguish opposite directions of rotation.

[NOAA CO-OPS, Boston 8443970](https://api.tidesandcurrents.noaa.gov/api/prod/datagetter?product=hourly_height&application=period_origin&begin_date=20230101&end_date=20231231&datum=MSL&station=8443970&time_zone=gmt&units=metric&format=json) returned 8,760 hourly heights in 2023, GMT, metres above MSL. [The extract](boston.csv) retains every third hour from January 1 at midnight ([NOAA terms](https://tidesandcurrents.noaa.gov/disclaimers.html)). The SHA-256 of the full response is `ffb08da3c65887b8522d34bb70b46c6990ed5ba7646a883d690c35d055634ff7`.

[Dawson and Fabrycky](https://arxiv.org/pdf/1005.4050) compare the amplitudes and phases of aliases in radial velocities. Here four regular subgrids give explicit rotations.

Use the [M₂ speed](https://tidesandcurrents.noaa.gov/publications/Tidal_Analysis_and_Predictions.pdf#page=103) of 28.984104 degrees per hour. In cycles per day set $f=28.984104/15$ and $ν=2-f$. On each grid $t=h/24+j/2$ days fit a separate intercept and $\Re(z_h e^{2πiνt})$ by least squares to 730 heights. Since $e^{4πit}=e^{2πih/12}$, conjugating the fast term gives

$$z_h=L+H e^{-2πih/12},$$

where $H$ is the conjugate of the coefficient at $f$ and $L$ is the coefficient at $ν$ in a two-wave signal. Three distinct phases suffice for full rank since a line meets a circle at most twice. The upper alias $2+ν$ reverses the rotation, giving the same sign flip at six hours.

Both rules were fixed before reading heights. They measure effect sizes on one record.

1. Require $|z_0|>0.5$ m and relative distances of $z_6$ from $-z_0$ and $z_0$ below 0.2 and above 1 respectively, dividing by $|z_0|$. The amplitude was 1.34429 m and the distances were 0.03002 and 1.97210.
2. Set $L=(z_0+z_6)/2$ and $H=(z_0-z_6)/2$. Require $|H|>5|L|$ and errors below $0.1|H|$ for both held-out predictions $L-iH$ and $L+iH$ at three and nine hours. The amplitudes were 1.32553 and 0.02018 m for H and L. The coefficient errors were 0.00728 and 0.02259 m. Individual heights also include weather and other constituents.

Both rules pass. Frequencies separated by eight cycles per day agree on the entire retained grid, so arbitrary additional waves remain ambiguous.
