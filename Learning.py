import telebot



bot = telebot.TeleBot('8069558200:AAFK2YCKAOSkpbaOLCbrjwAMFF2-KJk2ajM')



@bot.message_handler(commands=['start'])
def main(message):

    bot.send_message(message.chat.id, 'Привет!')


@bot.message_handler()
def text(message):
    if message.text.lower() == 'привет' :
        bot.send_message(message.chat.id, 'Привет!')

@bot.message_handler(content_types=['photo'])
def get_photo(message):
    bot.reply_to(message, 'Крутое фото!')

bot.polling(none_stop=True, interval=0, timeout=600)