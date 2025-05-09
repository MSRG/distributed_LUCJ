FROM  --platform=linux/amd64 debian:12
ENV PATH="/root/miniconda3/bin:${PATH}"
ARG PATH="/root/miniconda3/bin:${PATH}"
RUN apt-get update && \
	#rm -rf /var/lib/apt/lists/* && \
    apt-get install -y cmake wget git g++ gfortran vim && \ 
		git clone https://github.com/edeprince3/hilbert.git
COPY ./ ./ 

# Install Conda via shell script. It is is not in any main repo :( 
RUN mkdir -p /opt/conda 
RUN wget https://repo.anaconda.com/miniconda/Miniconda3-latest-Linux-x86_64.sh -O /opt/conda/miniconda.sh 
RUN bash /opt/conda/miniconda.sh -b -p /opt/miniconda 
# Install your environment.yml deps into base env 
# Uncomment once you are ready to start productionizing the image 

RUN . /opt/miniconda/bin/activate && conda install eigen pybind11 boost python=3.12 -y -c conda-forge && \
python -m pip install -r requirements.txt && \
echo ". /opt/miniconda/bin/activate" >> ~/.bashrc
