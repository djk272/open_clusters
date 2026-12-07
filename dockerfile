#Use base Python image

FROM python:latest

#Copy python code into container(code into working dir and data mounted to volume on PC)

RUN mkdir /root/open_clusters/
WORKDIR /root/open_clusters/
COPY requirements.txt .
COPY pm_membership.py .
COPY cluster_catalog_search.py .
COPY catalog_match_cluster_members.py .
COPY ztf_catalog_search.py .
COPY run.sh .

#Install any requirements

RUN python -m pip install --no-cache-dir --upgrade pip
RUN python -m pip install --no-cache-dir -r requirements.txt
RUN chmod +x run.sh


#Run python program
# Execute the shell script

#CMD ["./run.sh"]

#CMD [ "python", "./pm_membership.py"]
#CMD [ "python", "./cluster_catalog_search.py" ]
#CMD [ "python", "./catalog_match_cluster_members.py" ]
CMD [ "python", "./ztf_catalog_search.py" ]


##For every change to this file you must 
#docker rm --force <ContainerName>
#Make (rebuilds image to reflect changes)

#to run lastest docker img with mounted volume: docker run -v ~/open_clusters/data:/root/open_clusters/data -it $(docker build -q .)

