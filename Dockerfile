# RNAi/qPCR Validator - container image
# Build: docker build -t rnai-qpcr-validator .
# Run:   docker run --rm -p 3838:3838 rnai-qpcr-validator   ->  http://localhost:3838
FROM rocker/r-ver:4.4.2

# System libraries for svglite / openxlsx / fonts
RUN apt-get update && apt-get install -y --no-install-recommends \
      libcairo2-dev libfontconfig1-dev libfreetype6-dev libpng-dev libxml2-dev zlib1g-dev fonts-dejavu \
    && rm -rf /var/lib/apt/lists/*

RUN install2.r --error --skipinstalled \
      shiny bslib dplyr tidyr ggplot2 DT openxlsx scales ragg svglite multcomp \
    && rm -rf /tmp/downloaded_packages

RUN useradd --create-home shiny
WORKDIR /home/shiny/app
COPY app.R ./
COPY example-data ./example-data
USER shiny

EXPOSE 3838
CMD ["R", "-q", "-e", "shiny::runApp('/home/shiny/app', host = '0.0.0.0', port = 3838, launch.browser = FALSE)"]
