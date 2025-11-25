#!/usr/bin/env python
#/***************************************************************************************************
#* File Name:        headerutils.py 
#*                   
#* File Developer:   Xuanqi Chen (HKUST) 
#*                   
#* Software:         BOSIM Basic Optical Switch Integration Model 
#* Software Version: 4.0 
#* Author:           Xuanqi Chen (HKUST),  Jiang Xu (HKUST(GZ)) 
#*                   
#* Past Members:     Xianqing Zhang (HKUST(GZ)), Yuxiang Fu (HKUST), Yi-Shing Chang (Intel), Jun Feng (HKUST), Jiaxu Zhang (HKUST), Shixi Chen (HKUST)
#*                   
#* Website:          https://personal.hkust-gz.edu.cn/jiangxu/BOSIM.html
#*                   
#* The copyright information of this software can be found in the file COPYRIGHT. 
#*
#**************************************************************************************************/
# encoding: utf-8

# encoding: utf-8

# encoding: utf-8

from subprocess import call
import os

BOSIM_DEFAULT_COPYRIGHT_MESSAGE='The copyright information of this software can be found in the file COPYRIGHT.'
BOSIM_DEFAULT_WEBSITE='https://personal.hkust-gz.edu.cn/jiangxu/BOSIM.html'

def toList(arg):
    return arg if type(arg) == list else [arg,]

def bigMessage(message):
    return message.split(' ');

def printFrame(message, language, foot):
    outStr = ''
    if language == 'c':
        initComment = '/***************************************************************************************************'
        comment = ' *'
        endComment =  ' **************************************************************************************************/'
    elif language == 'python' or 'config':
        initComment = '# /**************************************************************************************************'
        comment = '# *'
        endComment =  '# *************************************************************************************************/'

    maxColumn = max(len(initComment),len(endComment))
    maxColumn = maxColumn

    # prefix
    prefix=0
    for item in message:
        prefix = max(prefix, len(item[0]))

    # print frame
    outStr += initComment + '\n'
    for line in message:
        outStr += comment + ' '
        column = prefix + len(comment)
        for index,word in enumerate(line):
            if index == 0:
                outStr += "".join(word.ljust(prefix+1))
            else:
                if column + len(word) > maxColumn:
                    column = prefix + len(comment)
                    outStr += '\n'
                    outStr += "".join(comment.ljust(prefix+len(comment)+2))
                outStr += word + ' '
            # adds 1 due to space.
            column = column + len(word) + 1
        outStr += '\n'

    # Foot
    column = len(comment);
    outStr += comment + ' '
    for word in foot:
        if column + len(word) > maxColumn:
            column = len(comment)
            outStr += '\n'
            outStr += comment + ' '
        outStr += word + ' '
        # adds 1 due to space.
        column = column + len(word) + 1
    outStr += '\n'+comment + '\n'
    outStr += endComment
    return outStr

# Function that prints out the header for application files.
def createApplicationHeader(fileName, applicationVersion, applicationDeveloper, software, authorList, website=None, copyrightMessage=None, language='c'):
    lines = [];
    lines.append(toList(''))
    lines.append(['File Name:',] + toList(fileName))
    lines.append(['Application Version:',] + toList(applicationVersion))
    lines.append(['Application Developer:',] + toList(applicationDeveloper))
    lines.append(toList(''))
    lines.append(['Software:',]+toList(software))
    lines.append(['Author:',] + toList(authorList))
    lines.append(['Website:',] + toList(website if website != None else BOSIM_DEFAULT_WEBSITE))
    lines.append(toList(''))

    # Foot
    foot = toList(bigMessage(BOSIM_DEFAULT_COPYRIGHT_MESSAGE if copyrightMessage == None else copyrightMessage))
    # print frame.
    return printFrame(lines, language, foot)

# Function that prints out the header for application files.
def createApplicationHeaderPast(fileName, applicationDeveloper, software, applicationVersion, authorList, pastMembers, website=None, copyrightMessage=None, language='c'):
    lines = [];
    lines.append(['File Name:',] + toList(fileName))
    lines.append(toList(''))
    lines.append(['Application Developer:',] + toList(applicationDeveloper))
    lines.append(toList(''))
    lines.append(['Software:',]+toList(software))
    lines.append(['Version:',] + toList(applicationVersion))
    lines.append(['Author:',] + toList(authorList))
    lines.append(toList(''))
    lines.append(['Past Members:',] + toList(pastMembers))
    lines.append(toList(''))
    lines.append(['Website:',] + toList(website if website != None else BOSIM_DEFAULT_WEBSITE))
    lines.append(toList(''))

    # Foot
    foot = toList(bigMessage(BOSIM_DEFAULT_COPYRIGHT_MESSAGE if copyrightMessage == None else copyrightMessage))
    # print frame.
    return printFrame(lines, language, foot)

# Function that prints out the header for softare development
def createSoftwareHeader(fileName, programDeveloper, software, softwareVersion, authorList, pastMembers, website=None, copyrightMessage=None, language='c', modifiedby=False):
    lines = [];
    lines.append(['File Name:',] + toList(fileName))
    lines.append(toList(''))
    if modifiedby == True:
        lines.append(['Modified by:',] + toList(programDeveloper))
    else:
        lines.append(['File Developer:',] + toList(programDeveloper))
        lines.append(toList(''))
        lines.append(['Software:',]+toList(software))
        lines.append(['Software Version:',]+toList(softwareVersion))
        lines.append(['Author:',] + toList(authorList))
        lines.append(toList(''))
        lines.append(['Past Members:',] + toList(pastMembers))
        lines.append(toList(''))
        lines.append(['Website:',] + toList(website if website != None else BOSIM_DEFAULT_WEBSITE))
    lines.append(toList(''))

    # Foot
    foot = toList(bigMessage(BOSIM_DEFAULT_COPYRIGHT_MESSAGE if copyrightMessage == None else copyrightMessage))
    # print frame.
    return  printFrame(lines, language, foot)

# Function that prepends a header to a list of files. User can use nameToken to replace given name token to the actual name of file.
# nameToken = pseudo name used to generate the header, that would be replaced by the actual name of the file.
def addHeaderFiles(files, header, nameToken=None, suppressPrint=False):
    files = [files,] if type(files) != list else files;
    errors = []
    for item in files:
        if nameToken != None:
            replacedHeader = header.replace(nameToken, os.path.split(item)[-1])
        else:
            replacedHeader = header;
        # replace comment.
        fileExtension = item.split('.')[-1]
        if fileExtension == 'py' or fileExtension == 'sh' or item.split('/')[-1] == "Makefile" or item.split('/')[-1] == "Makefile.include":
            replacedHeader = replacedHeader.replace('/*', '#/*')
            replacedHeader = replacedHeader.replace(' *', '#*');
        print(replacedHeader) if suppressPrint == False else ''
        # Check for execution format:
        try:
            executionLine = getExecutionLine(item);
        except:
            errors.append('Error ' + str(item))
        call('echo \"'+replacedHeader+'\" | cat - '+item+' > temp && mv temp '+ item, shell=True)
        if executionLine != '':
            call('echo \"'+executionLine+'\" | cat - '+item+' > temp && mv temp '+ item, shell=True)
    for error in errors:
        print(error)

def getExecutionLine(fileName):
    executionLine = ''
    file = open(fileName, 'r');
    data = file.readlines();
    file.close();
    if '#!' in data[0]:
        executionLine = data[0];
        del data[0]
        file = open(fileName, 'w');
        for line in data:
            file.write(line);
        file.close();
    return executionLine.rstrip()


def addReplaceHeader(files, header, nameToken=None, supressPrint=False):
    files = [files,] if type(files) != list else files;
    failedFile = [];
    validFiles = [];
    invalidFiles = [];
    for item in files:
        try:
            currentFile = open(item,'r');
        except:
            invalidFiles.append(item);
            break;
        validFiles.append(item);
        data = currentFile.readlines();
        currentFile.close();
        headerStart = False;
        headerFound = False;
        headerLocation = [];
        for i in range(len(data)):
            # limit search to first 21.
            if i > 21 and headerStart == False:
                break;
            if '/*' in data[i]:
                headerStart = True;
            if headerStart == True:
                headerLocation.append(i);
            if 'ece.ust' in data[i] and headerStart == True:
                headerFound = True;
            if '*/' in data[i]:
                headerStart == False;
                break;

        if headerFound == True:
            data = [i for j, i in enumerate(data) if j not in headerLocation]
            currentFile = open(item, 'w');
            for line in data:
                currentFile.write(line)
            currentFile.close()
    addHeaderFiles(validFiles, header, nameToken, supressPrint);
    if len(invalidFiles) != 0:
        print('Following files were wrong (check if they actually exist):')
        for name in invalidFiles:
            print(name + '\n')
    else:
        print('Replaced files finished!')
