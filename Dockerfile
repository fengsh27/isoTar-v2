FROM frankfeng78/isotar-v2-base:0.2.3

LABEL maintainer="rosario.distefano.ict@gmail.com"
ENV DEBIAN_FRONTEND=noninteractive

LABEL edu.osumc.dept="Department of Cancer Biology and Genetics - The Ohio State University" \
      edu.osumc.version="1.2" \
      edu.osumc.is-final="" \
      edu.osumc.released="March 27, 2020"

# Application version. Pass at build time: `--build-arg VERSION=$(cat VERSION)`.
# Exposed at runtime via ISOTAR_VERSION (read by app_v1/version.py and the
# /api/v1/version endpoint) and as a standard OCI image label.
ARG VERSION=unknown
ENV ISOTAR_VERSION=${VERSION}
LABEL org.opencontainers.image.version="${VERSION}" \
      org.opencontainers.image.title="isotar-v2-backend"

ADD tools /opt/
COPY v2/*.py /opt/v2/
COPY v2/opt/reference_files /opt/reference_files
# The 3' UTR references and TargetScan datasets are git-ignored, so they are
# copied from the build machine's disk with its file modes. Apptainer (e.g. on
# OSC) runs the image as a normal user, not root, so they must be readable by
# everyone. Images up to 0.3.41 shipped them root-only. Fail here rather than
# ship that again; a RUN chmod would copy ~8 GB into a new layer.
RUN bad=$(find /opt/reference_files /opt/TargetScan ! -perm -o=r | head -5); \
	[ -z "$bad" ] || { echo "Not readable by everyone (fix the checkout: chmod -R a+rX v2/opt/reference_files tools/TargetScan/Datasets):"; echo "$bad"; exit 1; }
# Per-species miRNA metadata: the human file is named without a prefix
# (mature_pre_mirna_ext.json); every other species ships as
# <species>_mature_pre_mirna_ext.json (e.g. mmu_, dre_, cel_, ...).
# v2/mirna_processing.py picks the right file at runtime from the miRBase
# prefix in the miRNA id, looking under ISOTAR_RESOURCES_DIR.
COPY v2/opt/resources /opt/resources
ENV ISOTAR_RESOURCES_DIR=/opt/resources
# Fail the build if the per-species files didn't make it into the image
# (e.g. accidental rename / removal under v2/opt/resources). The human file
# is required; we additionally require at least one <species>_*.json so a
# regression that silently drops every non-human file is caught here, not
# at job time.
RUN test -f /opt/resources/mature_pre_mirna_ext.json \
    && ls /opt/resources/*_mature_pre_mirna_ext.json >/dev/null \
    && echo "miRNA metadata present:" \
    && ls /opt/resources/*mature_pre_mirna_ext.json


RUN python3.6 -m pip install --no-cache-dir --upgrade "pip==21.3.1"

RUN ln -sf /usr/local/bin/python3.6 /usr/local/bin/python3

ENV DMISO_HOME=/opt/DMISO/DMISO-main
ENV PATH="${PATH}:${DMISO_HOME}"
RUN python3.6 -m pip install --no-cache-dir "tensorflow==1.15.0" "keras==2.3.1" "numpy" "h5py==2.10.0" \
	&& python3.6 -c "import tensorflow, keras; print('dmiso env ok')" \
	&& printf '%s\n' "#!/bin/sh" "exec /usr/local/bin/python3.6 ${DMISO_HOME}/dmiso.py \"$@\"" > /usr/local/bin/dmiso \
	&& chmod +x /usr/local/bin/dmiso

#########################
## R                   ##
#########################

RUN printf '%s\n' \
	"CXX=g++ -std=gnu++11" \
	"CXXFLAGS=-std=gnu++11" \
	"CXX11=g++ -std=gnu++11" \
	"CXX11FLAGS=-std=gnu++11" \
	> /etc/R/Makevars

RUN cd /opt/R \
	&& /usr/bin/Rscript -e "options(repos='https://cloud.r-project.org'); source('install_r_packages.R')" 

# Setup flask application
RUN mkdir -p /app
RUN python2.7 -m pip install --no-cache-dir --upgrade "pip==20.3.4" "setuptools==44.1.1" \
	&& python2.7 -m pip install --no-cache-dir "numpy==1.16.6" \
	&& python2.7 -m pip install --no-cache-dir -r /opt/requirements.txt

# Setup app_v1
COPY app_v1 /app_v1
# Bundle VERSION as a fallback for /api/v1/version when the build arg is omitted.
COPY VERSION /app_v1/VERSION
RUN python3.6 -m pip install --no-cache-dir -r /app_v1/requirements.txt \
    && mkdir -p /app/logs/celery /app/logs/gunicorn

# Literature verification: the model review step (app_v1/verification/llm_review.py)
# runs under python3.11 because the Anthropic SDK needs Python >= 3.10. Everything
# else in app_v1/verification is standard-library Python 3.6.
RUN python3.11 -m pip install --no-cache-dir -r /app_v1/verification/requirements-py311.txt

# python3.11 is built against a private OpenSSL (isotar-base.Dockerfile) whose
# openssldir holds no CA certificates, so every HTTPS call from python3.11
# failed with CERTIFICATE_VERIFY_FAILED and the model review could fetch no
# paper. Point that OpenSSL at the system bundle python3.6 and curl already use:
# the symlinks cover OpenSSL's default lookup (urllib), the env vars cover
# httpx/certifi in the Anthropic SDK and anything else that reads them. The
# check fails the build if python3.11 still trusts no CA.
RUN mkdir -p /usr/local/openssl-1.1.1 \
    && rm -rf /usr/local/openssl-1.1.1/certs /usr/local/openssl-1.1.1/cert.pem \
    && ln -s /etc/ssl/certs /usr/local/openssl-1.1.1/certs \
    && ln -s /etc/ssl/certs/ca-certificates.crt /usr/local/openssl-1.1.1/cert.pem \
    && python3.11 -c "import ssl; n = ssl.create_default_context().cert_store_stats()['x509_ca']; assert n > 0, 'python3.11 trusts no CA certificate'; print('python3.11 CA certificates:', n)"
ENV SSL_CERT_FILE=/etc/ssl/certs/ca-certificates.crt \
    SSL_CERT_DIR=/etc/ssl/certs

# Setup Vienna-rna
RUN cd /opt \
	&& dpkg -i viennarna_2.4.11-1_amd64.deb

# Setup Spatt
RUN cd /opt/spatt \
	&& mkdir build \
	&& cd build \
	&& cmake .. \
	&& make \
	&& make install

# Setup Phast and CLAPACK
RUN cd /opt/CLAPACK-3.2.1 && cp make.inc.example make.inc \
	&& cd /opt/CLAPACK-3.2.1 && make f2clib \
	&& cd /opt/CLAPACK-3.2.1 && make blaslib \
	&& cd /opt/CLAPACK-3.2.1 && make lib
	
RUN cd /opt/ \
	&& dpkg -i phast.v1_4.x86_64.deb

# miRanda setup
RUN cd /opt/miRanda \
	&& ./configure \
	&& make \
	&& make install

# miRmap 1.x removed -- superseded by pip-installed miRmap 2 (python3.11, see
# isotar-base.Dockerfile). The old /opt/miRmap/libs/default libspatt setup is
# no longer needed.

# RNAhybrid-2.1.2 setup
RUN cd /opt/RNAhybrid \
	&& make clean \
	&& ./configure \
        && make \
        && make install

###################################
## miRNA target prediction tools ##
###################################

#########################
## miRanda v3.3        ##
#########################
ENV PATH="${PATH}:/opt/miRanda/bin"

###########################
## miRmap 2 (python3.11)  ##
###########################
# miRmap 1.x removed. It ran under python2.7 and put /opt/miRmap/src on
# PYTHONPATH, which shadowed the pip-installed miRmap 2; miRmap 2 lives in
# python3.11 site-packages (isotar-base.Dockerfile) and needs no PATH /
# PYTHONPATH / LD_LIBRARY_PATH entries here.

###############################
## Setting PERL5LIB for PITA ##
###############################
ENV PERL5LIB=/opt/PITA64bit/lib

#########################
## RNAhybrid 2.1.2     ##
#########################
ENV PATH="${PATH}:/opt/RNAhybrid/src"

##########################
## PITA (v.6 31-Aug-08) ##
##########################
ENV PATH="${PATH}:/opt/PITA64bit"

#########################
## Spatt 2.0           ##
#########################
ENV PATH="${PATH}:/opt/spatt/build/src"

#########################
## TargetScan          ##
#########################
ENV PATH="${PATH}:/opt/TargetScan/TargetScan_70"
ENV PATH="${PATH}:/opt/TargetScan/TargetScan7_BL_PCT"
ENV PATH="${PATH}:/opt/TargetScan/TargetScan7_context_scores"

WORKDIR /app

COPY app /app

RUN mkdir -p /opt/TargetScan/Datasets \
	&& mkdir /input


# Setup nginx
RUN rm /etc/nginx/nginx.conf
COPY nginx.conf /etc/nginx/nginx.conf
RUN rm /etc/nginx/sites-enabled/default
COPY app.conf /etc/nginx/sites-available/
RUN ln -s /etc/nginx/sites-available/app.conf /etc/nginx/sites-enabled/app.conf

# Setup supervisord
RUN mkdir -p /var/log/supervisor
COPY app_supervisord.conf /etc/supervisor/conf.d/app_supervisord.conf
COPY app_gunicorn.conf /etc/supervisor/conf.d/app_gunicorn.conf

ADD rabbitmq.sh /opt/
RUN chmod a+x /opt/rabbitmq.sh

ADD kill_zombies.sh /opt/
RUN chmod a+x /opt/kill_zombies.sh

# Demo-job submitter, so an install from the image alone can build its demos
# (README, "Demo jobs"); it talks to the API at localhost:8080 by default.
COPY scripts/submit_demo_jobs.sh /opt/scripts/submit_demo_jobs.sh
RUN chmod a+x /opt/scripts/submit_demo_jobs.sh

# Start processes
CMD ["/usr/bin/supervisord"]
